// genecaller: a self-training prokaryotic gene finder.
//
// Coding model: phase-specific interpolated Markov chain (order K) against a
// strand-symmetric background chain, both trained on the input itself.
// Start model: start-codon type, positional upstream/downstream composition,
// a learned ribosome-binding k-mer table and an EM-learned SD motif.
// Gene selection: dynamic programming over all (start, stop) candidates on
// both strands with limited overlaps.
// Genetic code: standard, TGA-as-sense and TAG-as-sense models are trained and
// compared. Mixed or short contigs: one model per GC window, best per contig.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

using namespace std;

static uint8_t ENC[256];
static int POW4[13];
static int OFF[13];

static void init_tables() {
  memset(ENC, 4, sizeof ENC);
  ENC[(int)'A'] = ENC[(int)'a'] = 0;
  ENC[(int)'C'] = ENC[(int)'c'] = 1;
  ENC[(int)'G'] = ENC[(int)'g'] = 2;
  ENC[(int)'T'] = ENC[(int)'t'] = 3;
  ENC[(int)'U'] = ENC[(int)'u'] = 3;
  POW4[0] = 1;
  for (int i = 1; i < 13; i++) POW4[i] = POW4[i - 1] * 4;
  OFF[0] = 0;
  for (int k = 1; k < 13; k++) OFF[k] = OFF[k - 1] + POW4[k - 1] * 4;
}

// ---------------------------------------------------------------- params
struct Params {
  // coding model
  int K = 0;              // Markov order (0: chosen from the input size)
  double alpha = 16.0;    // interpolation pseudo-count
  int bgK = -1;           // background order cap (-1: same as K)
  double bg_w = 1.0;      // weight of non-gene sequence in the background (1: plain)
  int iters = 3;          // self-training rounds
  double train_min_llr = 0.0;
  int frame_filter = 1;   // 1: GC-rich input also tries a GC-frame filtered start set
  long k5_len = 1L << 40; // order 5 from this size on (off)
  // candidates and gene scores
  int minlen = 90;        // minimum complete gene length (nt, with stop)
  int minlen_edge = 90;   // minimum partial gene length
  double gene_pen = 6.0;  // per-gene penalty (nats)
  double edge_bonus = 0;  // start score of a gene cut at its 5' end by the contig end
  double open5_bonus = 2.5;  // bonus for genes in ORFs open at the 5' contig end
  double open3_bonus = 3.0;  // bonus for genes running off the 3' contig end
  double short_pen = -1;  // extra penalty for genes shorter than short_len (-1: automatic)
  double short_pen_big = 4.0;
  int short_len = 180;
  double len_bonus = 0.0; // per-base gene bonus (off)
  double stop_scale = 0.0;  // stop-codon context feature (off)
  // overlaps
  int ovl_same = 60;      // max overlap of same-strand neighbours
  int ovl_conv = 75;      // max overlap of convergent 3' ends
  int ovl_div = 30;       // max overlap of divergent 5' ends
  double ovl_pen = 0.0;   // constant cost of any overlap (off)
  int meta_all_codes = 0; // metagenome mode: offer every code to every contig
  // start model
  double type_scale = 1.5, pos_scale = 1.0, rbs_scale = 1.0, pwm_scale = 1.0;
  int pos_up = 20;        // upstream positions of the positional model
  int pos_dn = 9;         // downstream positions (+3..) of the positional model
  double start_beta = 1.0;  // weight of coding evidence when re-choosing starts after the DP
  double ovl14_bonus = 1.0;  // start overlapping the upstream stop by 1 or 4 nt
  double junction_bonus = 0.0;  // DP bonus for same-strand neighbours overlapping by 1 or 4 nt
  double type_prior = 0.0;  // pseudo-count weight of the generic start-codon prior
  int n_break = 1;        // codons with unknown bases break open reading frames
  int pwm_bg_true = 1;    // motif EM against the composition of true windows
  int pwm_gate = 1;       // keep the motif only if it is SD-like
  // gap rescue (small genomes)
  double rescue = -1;     // -1: automatic
  double rescue_small = 8.0;
  long rescue_max_len = 250000;
  int rescue_ovl = 60;
  int rescue_minlen = 150;
  double rescue_slope = 0.0;
  // metagenome mode
  int meta = -1;          // -1: automatic, 0/1: forced
  long meta_min_bin = 150000;
  int meta_cands = 3;
  int meta_rounds = 0;
  long meta_k4 = 400000;
  double bin_step = 0.03, bin_half = 0.045;
  double meta_win = 0.0301, meta_win_noise = 0.0;
  double alt_margin = 0.0;
  double meta_gc_pen = 0.0;
  double meta_bgsel = 0.0;
  double demote_margin = 1.5;
  // misc
  int threads = 1;
  int verbose = 0;
  int force_code = 0;     // stop mask: 7 standard, 3 TGA sense, 5 TAG sense
  int dump = 0;
};
static Params P;
static int g_dump_now = 0;
static int g_KI = 5;  // order of the per-position context index
static double g_keep_floor = 0;  // candidates kept down to this negative weight

// ---------------------------------------------------------------- contigs
struct Contig {
  string name;
  vector<uint8_t> s[2];  // forward, reverse complement
  vector<int32_t> idx[2];  // context index (order K) per position, -1 for N
  int L = 0;
  double gc = 0.5;
  long acgt = 0;  // number of known bases
};

static bool read_fasta(const char* path, vector<Contig>& cs) {
  FILE* fp = fopen(path, "rb");
  if (!fp) return false;
  string buf;
  {
    vector<char> tmp(1 << 20);
    size_t n;
    while ((n = fread(tmp.data(), 1, tmp.size(), fp)) > 0) buf.append(tmp.data(), n);
  }
  fclose(fp);
  size_t i = 0, N = buf.size();
  long cur = -1;
  while (i < N) {
    size_t j = buf.find_first_of("\n\r", i);
    if (j == string::npos) j = N;
    if (buf[i] == '>') {
      // name: first whitespace-delimited word after '>'
      cs.emplace_back();
      cur = (long)cs.size() - 1;
      size_t k0 = i + 1;
      while (k0 < j && isspace((unsigned char)buf[k0])) k0++;
      size_t k = k0;
      while (k < j && !isspace((unsigned char)buf[k])) k++;
      cs[cur].name = buf.substr(k0, k - k0);
    } else if (cur >= 0) {
      // like the scorer: trim the line ends, every other character is a base
      // (anything but ACGT/U is unknown)
      size_t a = i, b = j;
      while (a < b && isspace((unsigned char)buf[a])) a++;
      while (b > a && isspace((unsigned char)buf[b - 1])) b--;
      vector<uint8_t>& s = cs[cur].s[0];
      for (size_t k = a; k < b; k++) s.push_back(ENC[(unsigned char)buf[k]]);
    }
    i = j + 1;
  }
  {
    // a repeated name: the scorer keeps the last sequence, so do the same
    vector<string> names;
    for (auto& c : cs) names.push_back(c.name);
    sort(names.begin(), names.end());
    if (adjacent_find(names.begin(), names.end()) != names.end()) {
      vector<pair<string, size_t>> last;
      for (size_t i = 0; i < cs.size(); i++) last.push_back({cs[i].name, i});
      sort(last.begin(), last.end());
      vector<uint8_t> keep(cs.size(), 0);
      for (size_t i = 0; i < last.size(); i++)
        if (i + 1 == last.size() || last[i + 1].first != last[i].first) keep[last[i].second] = 1;
      vector<Contig> kept;
      for (size_t i = 0; i < cs.size(); i++)
        if (keep[i]) kept.push_back(std::move(cs[i]));
      cs.swap(kept);
    }
  }
  for (auto& c : cs) {
    c.L = (int)c.s[0].size();
    c.s[1].resize(c.L);
    long g = 0, at = 0;
    for (int k = 0; k < c.L; k++) {
      uint8_t b = c.s[0][c.L - 1 - k];
      c.s[1][k] = b < 4 ? 3 - b : 4;
      if (b == 1 || b == 2) g++;
      else if (b == 0 || b == 3) at++;
    }
    c.gc = (g + at) ? (double)g / (g + at) : 0.5;
    c.acgt = g + at;
  }
  return true;
}

static void build_index(Contig& c, int K) {
  for (int st = 0; st < 2; st++) {
    const vector<uint8_t>& s = c.s[st];
    vector<int32_t>& idx = c.idx[st];
    idx.assign(c.L, -1);
    int run = 0;
    uint32_t code = 0;
    uint32_t mask = POW4[K] - 1;
    for (int i = 0; i < c.L; i++) {
      uint8_t x = s[i];
      if (x < 4) {
        int k = run < K ? run : K;
        uint32_t ctx = code & (POW4[k] - 1);
        idx[i] = OFF[k] + ctx * 4 + x;
        code = ((code << 2) | x) & mask;
        run++;
      } else {
        run = 0;
        code = 0;
      }
    }
  }
}

// ---------------------------------------------------------------- codes
struct Code {
  bool stop[65];
  bool start[65];
  int stopmask;  // bit0 TAA, bit1 TAG, bit2 TGA
};
static const int C_TAA = 48, C_TAG = 50, C_TGA = 56;
static const int C_ATG = 14, C_GTG = 46, C_TTG = 62;

static Code make_code(int stopmask) {
  Code c;
  memset(c.stop, 0, sizeof c.stop);
  memset(c.start, 0, sizeof c.start);
  c.stopmask = stopmask;
  if (stopmask & 1) c.stop[C_TAA] = true;
  if (stopmask & 2) c.stop[C_TAG] = true;
  if (stopmask & 4) c.stop[C_TGA] = true;
  c.start[C_ATG] = c.start[C_GTG] = c.start[C_TTG] = true;
  return c;
}

static inline int codon_at(const uint8_t* s, int i) {
  uint8_t a = s[i], b = s[i + 1], c = s[i + 2];
  if ((a | b | c) & 4) return 64;
  return a * 16 + b * 4 + c;
}
static inline int start_type(int cd) {
  return cd == C_ATG ? 0 : cd == C_GTG ? 1 : cd == C_TTG ? 2 : 3;
}

// ---------------------------------------------------------------- Markov
struct Markov {
  int K = 0, nph = 1, tot = 0;
  vector<double> cnt;
  vector<float> lp;
  void init(int K_, int nph_) {
    K = K_;
    nph = nph_;
    tot = OFF[K + 1];
    cnt.assign((size_t)nph * tot, 0.0);
    lp.assign((size_t)nph * tot, 0.0f);
  }
  void clear() { fill(cnt.begin(), cnt.end(), 0.0); }
  int maxk = -1;  // highest order that receives counts (-1: K)
  inline void add(const uint8_t* s, int i, int ph, double w = 1.0) {
    uint8_t x = s[i];
    if (x >= 4) return;
    double* c = &cnt[(size_t)ph * tot];
    uint32_t ctx = 0;
    int top = maxk >= 0 && maxk < K ? maxk : K;
    for (int k = 0; k <= K; k++) {
      c[OFF[k] + ctx * 4 + x] += w;
      if (k == top || i - k - 1 < 0) break;
      uint8_t y = s[i - k - 1];
      if (y >= 4) break;
      ctx += y * POW4[k];
    }
  }
  void finalize(double alpha) {
    vector<double> prob(tot);
    for (int ph = 0; ph < nph; ph++) {
      double* c = &cnt[(size_t)ph * tot];
      for (int k = 0; k <= K; k++) {
        for (int ctx = 0; ctx < POW4[k]; ctx++) {
          double n = 0;
          for (int x = 0; x < 4; x++) n += c[OFF[k] + ctx * 4 + x];
          for (int x = 0; x < 4; x++) {
            double prev = k == 0 ? 0.25 : prob[OFF[k - 1] + (ctx % POW4[k - 1]) * 4 + x];
            double p = (c[OFF[k] + ctx * 4 + x] + alpha * prev) / (n + alpha);
            prob[OFF[k] + ctx * 4 + x] = p;
          }
        }
      }
      for (int j = 0; j < tot; j++) lp[(size_t)ph * tot + j] = (float)log(prob[j]);
    }
  }
};

// ---------------------------------------------------------------- start model
static const int UPW = 20;  // upstream positions -20..-1
static const int DNW = 30;  // downstream positions +3..+32 (P.pos_dn used)
static const int NPOS = UPW + DNW;
static const int RBS_K = 4;
static const int RBS_BINS = 4;

static inline int rbs_bin(int spacer) {
  // spacer = distance from k-mer end to the start codon
  if (spacer < 3) return -1;
  if (spacer <= 5) return 0;
  if (spacer <= 8) return 1;
  if (spacer <= 11) return 2;
  if (spacer <= 15) return 3;
  return -1;
}

// Ribosome-binding motif: a position weight matrix of width MW whose last base
// lies SP_MIN..SP_MAX bases upstream of the start codon.
static const int MW = 6;
static const int SP_MIN = 3, SP_MAX = 14;
static const int NSP = SP_MAX - SP_MIN + 1;
static const int RB_NB = 10;

struct StartModel {
  float type_w[4] = {0, 0, 0, 0};
  float pos_w[NPOS][4];
  float rbs_w[RBS_BINS][256];
  bool use_pos = false, use_rbs = false;
  bool use_pwm = false;
  float pwm[MW][4];      // log(P_motif / P_background)
  float sp_lp[NSP];      // log prior of the spacer length
  float rb_cut[RB_NB - 1];
  float rb_w[RB_NB];     // calibrated weight per motif-score bin
  StartModel() {
    memset(pos_w, 0, sizeof pos_w);
    memset(rbs_w, 0, sizeof rbs_w);
    memset(pwm, 0, sizeof pwm);
    memset(sp_lp, 0, sizeof sp_lp);
    memset(rb_cut, 0, sizeof rb_cut);
    memset(rb_w, 0, sizeof rb_w);
    type_w[0] = 0.0f;
    type_w[1] = -1.0f;
    type_w[2] = -1.5f;
    type_w[3] = 0.0f;
  }
};

static inline float rbs_score(const StartModel& sm, const uint8_t* s, int a) {
  float best = 0;
  // k-mer occupying [p, p+RBS_K) with spacer = a - (p + RBS_K)
  for (int sp = 3; sp <= 15; sp++) {
    int p = a - sp - RBS_K;
    if (p < 0) break;
    int code = 0;
    bool ok = true;
    for (int j = 0; j < RBS_K; j++) {
      uint8_t x = s[p + j];
      if (x >= 4) { ok = false; break; }
      code = code * 4 + x;
    }
    if (!ok) continue;
    float v = sm.rbs_w[rbs_bin(sp)][code];
    if (v > best) best = v;
  }
  return best;
}

// log of sum over spacers of prior(spacer) * motif likelihood ratio
static inline float pwm_raw(const StartModel& sm, const uint8_t* s, int a) {
  double acc = 0;
  for (int sp = SP_MIN; sp <= SP_MAX; sp++) {
    int p = a - sp - MW;
    if (p < 0) break;
    float v = sm.sp_lp[sp - SP_MIN];
    bool ok = true;
    for (int j = 0; j < MW; j++) {
      uint8_t x = s[p + j];
      if (x >= 4) { ok = false; break; }
      v += sm.pwm[j][x];
    }
    if (ok) acc += exp((double)v);
  }
  return acc > 1e-9 ? (float)log(acc) : -20.7f;
}

static inline int rb_bin(const StartModel& sm, float r) {
  int b = 0;
  while (b < RB_NB - 1 && r > sm.rb_cut[b]) b++;
  return b;
}

static inline float start_score(const StartModel& sm, const uint8_t* s, int L, int a, int type) {
  if (type == 3) return (float)P.edge_bonus;
  float sc = sm.type_w[type] * (float)P.type_scale;
  if (sm.use_pos) {
    float ps = 0;
    for (int k = UPW - P.pos_up; k < UPW; k++) {
      int p = a - UPW + k;
      if (p < 0) continue;
      uint8_t x = s[p];
      if (x < 4) ps += sm.pos_w[k][x];
    }
    for (int k = 0; k < P.pos_dn; k++) {
      int p = a + 3 + k;
      if (p >= L) break;
      uint8_t x = s[p];
      if (x < 4) ps += sm.pos_w[UPW + k][x];
    }
    sc += (float)P.pos_scale * ps;
  }
  if (sm.use_rbs) sc += (float)P.rbs_scale * rbs_score(sm, s, a);
  if (sm.use_pwm) sc += (float)P.pwm_scale * sm.rb_w[rb_bin(sm, pwm_raw(sm, s, a))];
  return sc;
}

// ---------------------------------------------------------------- model
struct Model {
  Code code;
  int K = 5;
  Markov cod, bg;
  vector<float> D;  // 3 * tot: coding minus background log-prob
  StartModel sm;
  vector<float> bgD;  // background log-prob laid out for the index order KI
  float stop_w[256];  // stop codon and the base after it: genes vs all ORF ends
  bool use_stop = false;
  // D is laid out for the global index order KI; a model of lower order K
  // reads the K nearest bases of each KI context.
  void make_D() {
    int KI = g_KI;
    int tot = OFF[KI + 1];
    D.assign((size_t)3 * tot, 0.0f);
    bgD.assign((size_t)tot, 0.0f);
    for (int ph = 0; ph < 3; ph++)
      for (int k = 0; k <= KI; k++) {
        int km = k < K ? k : K;
        for (int ctx = 0; ctx < POW4[k]; ctx++)
          for (int x = 0; x < 4; x++) {
            int j = OFF[k] + ctx * 4 + x;
            int jm = OFF[km] + (ctx % POW4[km]) * 4 + x;
            D[(size_t)ph * tot + j] = cod.lp[(size_t)ph * cod.tot + jm] - bg.lp[jm];
            if (ph == 0) bgD[j] = bg.lp[jm];
          }
      }
  }
};

// ---------------------------------------------------------------- candidates
struct Cand {
  int32_t a, b;  // strand coordinates: first base, last base
  float w, llr, ss;
  uint8_t strand, type, open3;
};

struct Gene {
  int32_t a, b;
  float w, llr, ss;
  uint8_t strand, type, open3;
};

// Enumerate scored candidates of one strand of a contig.
static void scan_strand(const Contig& c, int st, const Model& M, vector<Cand>& out) {
  const uint8_t* s = c.s[st].data();
  const int32_t* idx = c.idx[st].data();
  const int L = c.L;
  const int tot = OFF[g_KI + 1];
  const float* D0 = M.D.data();
  const float* D1 = D0 + tot;
  const float* D2 = D1 + tot;
  const float* Dp[3] = {D0, D1, D2};
  vector<int> starts;
  for (int f = 0; f < 3; f++) {
    int begin = f;
    bool open5 = true;
    starts.clear();
    int i = f;
    auto process = [&](int e, bool open3) {
      // coding region [begin, e); gene last base b
      int b = open3 ? e - 1 : e + 2;
      if (e - begin < 3) return;
      // candidate starts: starts[] plus the edge if open5 (a start codon that
      // is itself the first codon at the edge is treated as the edge)
      int ns = (int)starts.size();
      bool edge = open5;
      // stop-codon context feature, shared by all starts of this ORF
      float sfeat = 0;
      if (!open3 && M.use_stop) {
        int cd = codon_at(s, e);
        int nx = e + 3 < L ? s[e + 3] : 4;
        if (cd < 64 && nx < 4) sfeat = (float)P.stop_scale * M.stop_w[cd * 4 + nx];
      }
      // walk backward
      double cum = 0;
      int pos = e - 1;
      int si = ns - 1;
      auto emit = [&](int a, int type) {
        int len = b - a + 1;
        bool partial = (type == 3) || open3;
        if (len < (partial ? P.minlen_edge : P.minlen)) return;
        float ss = start_score(M.sm, s, L, a, type);
        double pen = P.gene_pen;
        if (open5) pen -= P.open5_bonus;
        if (open3) pen -= P.open3_bonus;
        if (len < P.short_len) pen += P.short_pen * (double)(P.short_len - len) / (P.short_len - 90);
        pen -= P.len_bonus * len;
        float w = (float)(cum + ss + sfeat - pen);
        if (g_dump_now && type != 3) {
          int lf = st == 0 ? a : L - 1 - b, rf = st == 0 ? b : L - 1 - a;
          fprintf(stderr, "CAND\t%s\t%d\t%d\t%c\t%.2f\t%.2f\n", c.name.c_str(), lf + 1, rf + 1, st == 0 ? '+' : '-', cum, ss);
        }
        if (w <= -g_keep_floor) return;
        Cand cd;
        cd.a = a;
        cd.b = b;
        cd.w = w;
        cd.llr = (float)cum;
        cd.ss = ss;
        cd.strand = (uint8_t)st;
        cd.type = (uint8_t)type;
        cd.open3 = open3 ? 1 : 0;
        out.push_back(cd);
      };
      while (si >= 0) {
        int a = starts[si];
        while (pos >= a) {
          int j = idx[pos];
          if (j >= 0) cum += Dp[(pos - begin) % 3][j];
          pos--;
        }
        if (edge && a == begin) break;  // handled as edge below
        emit(a, start_type(codon_at(s, a)));
        si--;
      }
      if (edge) {
        while (pos >= begin) {
          int j = idx[pos];
          if (j >= 0) cum += Dp[(pos - begin) % 3][j];
          pos--;
        }
        emit(begin, 3);
      }
    };
    for (; i + 2 < L; i += 3) {
      int cd = codon_at(s, i);
      if (M.code.stop[cd]) {
        process(i, false);
        starts.clear();
        begin = i + 3;
        open5 = false;
      } else if (cd == 64 && P.n_break) {
        // unknown bases (assembly gap): no gene runs through them; a gene may
        // start right after them as if at a contig end, none may end there
        starts.clear();
        begin = i + 3;
        open5 = true;
      } else if (M.code.start[cd]) {
        starts.push_back(i);
      }
    }
    process(i, true);
  }
}

// ---------------------------------------------------------------- DP
struct FenMax {
  vector<float> v;
  vector<int> id;
  int n = 0;
  void init(int n_) {
    n = n_;
    v.assign(n + 1, -1e30f);
    id.assign(n + 1, -1);
  }
  void update(int pos, float val, int gid) {
    for (int i = pos + 1; i <= n; i += i & -i)
      if (val > v[i]) { v[i] = val; id[i] = gid; }
  }
  void query(int pos, float& best, int& bid) const {
    best = -1e30f;
    bid = -1;
    for (int i = pos + 1; i > 0; i -= i & -i)
      if (v[i] > best) { best = v[i]; bid = id[i]; }
  }
};

static double run_dp(const vector<Cand>& C, int L, vector<int>& chosen) {
  chosen.clear();
  int n = (int)C.size();
  if (n == 0) return 0;
  vector<int> Lf(n), Rf(n);
  for (int g = 0; g < n; g++) {
    if (C[g].strand == 0) { Lf[g] = C[g].a; Rf[g] = C[g].b; }
    else { Lf[g] = L - 1 - C[g].b; Rf[g] = L - 1 - C[g].a; }
  }
  vector<uint64_t> ev;
  ev.reserve((size_t)n * 3);
  for (int g = 0; g < n; g++) {
    int st = C[g].strand;
    ev.push_back(((uint64_t)(Rf[g] + 2) << 34) | ((uint64_t)0 << 32) | (uint32_t)g);
    int os = P.ovl_same;
    int oo = st == 1 ? P.ovl_conv : P.ovl_div;  // pred + then g - : convergent
    int xs = min(Lf[g] - 1 + os, Rf[g] - 1);
    int xo = min(Lf[g] - 1 + oo, Rf[g] - 1);
    ev.push_back(((uint64_t)(xs + 2) << 34) | ((uint64_t)1 << 32) | (uint32_t)g);
    ev.push_back(((uint64_t)(xo + 2) << 34) | ((uint64_t)2 << 32) | (uint32_t)g);
    if (P.ovl_pen > 0) ev.push_back(((uint64_t)(Lf[g] - 1 + 2) << 34) | ((uint64_t)3 << 32) | (uint32_t)g);
  }
  sort(ev.begin(), ev.end());
  FenMax T[2];
  T[0].init(L);
  T[1].init(L);
  vector<float> bp(n, 0.0f), best(n, 0.0f);
  vector<int> pr(n, -1);
  // best chain value per (strand, right end), for operon junction bonuses
  const bool junc = P.junction_bonus != 0;
  vector<float> bestR[2];
  vector<int> idR[2];
  if (junc)
    for (int t = 0; t < 2; t++) { bestR[t].assign(L + 1, -1e30f); idR[t].assign(L + 1, -1); }
  for (uint64_t e : ev) {
    int g = (int)(e & 0xffffffffu);
    int kind = (int)((e >> 32) & 3);
    int st = C[g].strand;
    if (kind == 0) {
      best[g] = C[g].w + bp[g];
      T[st].update(Lf[g], best[g], g);
      if (junc && best[g] > bestR[st][Rf[g]]) { bestR[st][Rf[g]] = best[g]; idR[st][Rf[g]] = g; }
    } else if (kind == 3) {
      // predecessors that do not overlap at all: no overlap penalty
      if (Lf[g] > 0)
        for (int t = 0; t < 2; t++) {
          float v;
          int id;
          T[t].query(Lf[g] - 1, v, id);
          if (v > bp[g]) { bp[g] = v; pr[g] = id; }
        }
    } else {
      int t = kind == 1 ? st : 1 - st;
      if (Lf[g] > 0) {
        float v;
        int id;
        T[t].query(Lf[g] - 1, v, id);
        v -= (float)P.ovl_pen;
        if (v > bp[g]) { bp[g] = v; pr[g] = id; }
      }
      if (junc && kind == 1) {
        // same-strand predecessor whose end overlaps this gene by 1 or 4 nt
        for (int o : {1, 4}) {
          int r = Lf[g] + o - 1;
          if (r >= Rf[g] || r > L) continue;
          float v = bestR[st][r];
          if (v < -1e29f) continue;
          v += (float)P.junction_bonus;
          if (v > bp[g]) { bp[g] = v; pr[g] = idR[st][r]; }
        }
      }
    }
  }
  int gm = -1;
  float bm = 0;
  for (int g = 0; g < n; g++)
    if (best[g] > bm) { bm = best[g]; gm = g; }
  while (gm >= 0) {
    chosen.push_back(gm);
    gm = pr[gm];
  }
  reverse(chosen.begin(), chosen.end());
  return bm;
}

// Predict genes of one contig with a model; returns the DP total score.
static double predict_contig(const Contig& c, const Model& M, vector<Gene>& genes) {
  genes.clear();
  if (c.L < 3) return 0;
  vector<Cand> C;
  scan_strand(c, 0, M, C);
  scan_strand(c, 1, M, C);
  vector<int> ch;
  double sc;
  if (P.rescue > 0) {
    // first pass on positive candidates only
    vector<Cand> Cp;
    vector<int> idx;
    for (size_t i = 0; i < C.size(); i++)
      if (C[i].w > 0) { Cp.push_back(C[i]); idx.push_back((int)i); }
    run_dp(Cp, c.L, ch);
    // coverage of the first solution, both strands
    vector<int> cov(c.L + 1, 0);
    for (int g : ch) {
      const Cand& x = Cp[g];
      int lf = x.strand == 0 ? x.a : c.L - 1 - x.b, rf = x.strand == 0 ? x.b : c.L - 1 - x.a;
      cov[lf]++;
      cov[rf + 1]--;
    }
    vector<int> pre(c.L + 1, 0);  // prefix count of covered positions
    int run = 0;
    for (int i = 0; i < c.L; i++) { run += cov[i]; pre[i + 1] = pre[i] + (run > 0); }
    // candidates lying in uncovered stretches get a bonus; second pass
    vector<Cand> C2;
    for (auto& x : C) {
      int lf = x.strand == 0 ? x.a : c.L - 1 - x.b, rf = x.strand == 0 ? x.b : c.L - 1 - x.a;
      int len = rf - lf + 1;
      int covd = pre[rf + 1] - pre[lf];
      Cand y = x;
      if (covd <= P.rescue_ovl && len >= P.rescue_minlen) y.w += (float)(P.rescue + P.rescue_slope * (len - P.rescue_minlen));
      if (y.w > 0) C2.push_back(y);
    }
    C.swap(C2);
    sc = run_dp(C, c.L, ch);
  } else {
    sc = run_dp(C, c.L, ch);
  }
  if ((P.start_beta != 1.0 || P.ovl14_bonus != 0) && !ch.empty()) {
    // re-choose each start with the coding evidence down-weighted, keeping
    // the overlap rules with the neighbouring genes
    vector<int> order(C.size());
    for (size_t i = 0; i < C.size(); i++) order[i] = (int)i;
    sort(order.begin(), order.end(), [&](int x, int y) {
      if (C[x].strand != C[y].strand) return C[x].strand < C[y].strand;
      return C[x].b < C[y].b;
    });
    auto lfrf = [&](const Cand& x, int& lf, int& rf) {
      if (x.strand == 0) { lf = x.a; rf = x.b; }
      else { lf = c.L - 1 - x.b; rf = c.L - 1 - x.a; }
    };
    auto ovl_lim = [&](int left_strand, int right_strand) {
      if (left_strand == right_strand) return P.ovl_same;
      return left_strand == 0 ? P.ovl_conv : P.ovl_div;
    };
    for (size_t k = 0; k < ch.size(); k++) {
      const Cand& cur = C[ch[k]];
      if (cur.type == 3) continue;
      // candidates of the same ORF: same strand and same 3' end
      auto lo = lower_bound(order.begin(), order.end(), ch[k], [&](int x, int y) {
        if (C[x].strand != C[y].strand) return C[x].strand < C[y].strand;
        return C[x].b < C[y].b;
      });
      // bonus when the start codon overlaps the stop of the upstream gene on
      // the same strand by 1 or 4 nt (TAATG / ATGA operon junctions)
      auto opbonus = [&](const Cand& y) -> double {
        if (P.ovl14_bonus == 0) return 0;
        int lf, rf;
        lfrf(y, lf, rf);
        int o = -1000;
        if (y.strand == 0 && k > 0 && C[ch[k - 1]].strand == 0) {
          int plf, prf;
          lfrf(C[ch[k - 1]], plf, prf);
          o = prf - lf + 1;
        } else if (y.strand == 1 && k + 1 < ch.size() && C[ch[k + 1]].strand == 1) {
          int nlf, nrf;
          lfrf(C[ch[k + 1]], nlf, nrf);
          o = rf - nlf + 1;
        }
        return (o == 1 || o == 4) ? P.ovl14_bonus : 0;
      };
      int best = ch[k];
      double bs = cur.w - (1.0 - P.start_beta) * cur.llr + opbonus(cur);
      for (auto it = lo; it != order.end() && C[*it].strand == cur.strand && C[*it].b == cur.b; ++it) {
        const Cand& y = C[*it];
        if (y.type == 3) continue;
        double v = y.w - (1.0 - P.start_beta) * y.llr + opbonus(y);
        if (v <= bs) continue;
        int lf, rf;
        lfrf(y, lf, rf);
        bool ok = true;
        if (k > 0) {
          int plf, prf;
          lfrf(C[ch[k - 1]], plf, prf);
          if (plf >= lf || prf >= rf || prf - lf + 1 > ovl_lim(C[ch[k - 1]].strand, y.strand)) ok = false;
        }
        if (ok && k + 1 < ch.size()) {
          int nlf, nrf;
          lfrf(C[ch[k + 1]], nlf, nrf);
          if (nrf <= rf || nlf <= lf || rf - nlf + 1 > ovl_lim(y.strand, C[ch[k + 1]].strand)) ok = false;
        }
        if (ok) { bs = v; best = *it; }
      }
      ch[k] = best;
    }
  }
  for (int g : ch) {
    const Cand& x = C[g];
    Gene gn;
    gn.a = x.a;
    gn.b = x.b;
    gn.w = x.w;
    gn.llr = x.llr;
    gn.ss = x.ss;
    gn.strand = x.strand;
    gn.type = x.type;
    gn.open3 = x.open3;
    genes.push_back(gn);
  }
  return sc;
}

// ---------------------------------------------------------------- threading
static void parallel_for(int n, int nthreads, const function<void(int, int)>& fn) {
  if (nthreads <= 1 || n <= 1) {
    for (int i = 0; i < n; i++) fn(i, 0);
    return;
  }
  atomic<int> next(0);
  vector<thread> th;
  int nt = min(nthreads, n);
  for (int t = 0; t < nt; t++)
    th.emplace_back([&, t]() {
      for (;;) {
        int i = next.fetch_add(1);
        if (i >= n) break;
        fn(i, t);
      }
    });
  for (auto& x : th) x.join();
}

// ---------------------------------------------------------------- training
static void train_background(Model& M, const vector<Contig*>& cs, const vector<vector<Gene>>* genes = nullptr) {
  M.bg.init(M.K, 1);
  M.bg.maxk = P.bgK;
  vector<uint8_t> mask;
  for (size_t ci = 0; ci < cs.size(); ci++) {
    const Contig* c = cs[ci];
    for (int st = 0; st < 2; st++) {
      const uint8_t* s = c->s[st].data();
      if (genes) {
        // leave out the sense strand of predicted genes
        mask.assign(c->L, 0);
        for (const Gene& g : (*genes)[ci])
          if (g.strand == st)
            for (int i = g.a; i <= g.b; i++) mask[i] = 1;
        for (int i = 0; i < c->L; i++)
          if (!mask[i]) M.bg.add(s, i, 0, P.bg_w);
        for (int i = 0; i < c->L; i++)
          if (mask[i]) M.bg.add(s, i, 0, 1.0);
      } else {
        for (int i = 0; i < c->L; i++) M.bg.add(s, i, 0);
      }
    }
  }
  M.bg.finalize(P.alpha);
}

static void add_gene_counts(Markov& cod, const Contig& c, const Gene& g) {
  const uint8_t* s = c.s[g.strand].data();
  int end = g.open3 ? g.b : g.b - 3;  // last coding base
  for (int i = g.a; i <= end; i++) cod.add(s, i, (i - g.a) % 3);
}

// Initial training set: long ORFs, greedily non-overlapping, longest first.
static void initial_genes(const vector<Contig*>& cs, const Code& code, vector<vector<Gene>>& out, bool frame_filter) {
  struct O { int c; int st; int a, b; int lf, rf; int open3; int good; };
  vector<O> orfs;
  long total = 0;
  for (size_t ci = 0; ci < cs.size(); ci++) {
    const Contig& c = *cs[ci];
    total += c.L;
    for (int st = 0; st < 2; st++) {
      const uint8_t* s = c.s[st].data();
      for (int f = 0; f < 3; f++) {
        int first_start = f;  // the contig edge opens the first ORF
        int i = f;
        auto take = [&](int a, int b, int open3) {
          if (a < 0 || b - a + 1 < 300) return;
          O o;
          o.open3 = open3;
          o.c = (int)ci;
          o.st = st;
          o.a = a;
          o.b = b;
          if (st == 0) { o.lf = o.a; o.rf = o.b; }
          else { o.lf = c.L - 1 - o.b; o.rf = c.L - 1 - o.a; }
          orfs.push_back(o);
        };
        for (; i + 2 < c.L; i += 3) {
          int cd = codon_at(s, i);
          if (code.stop[cd]) {
            take(first_start, i + 2, 0);
            first_start = -1;
          } else if (code.start[cd] && first_start < 0) {
            first_start = i;
          }
        }
        take(first_start, i - 1, 1);
      }
    }
  }
  // In GC-rich genomes long shadow ORFs are common; the third codon position
  // of real genes carries the highest GC, that of their shadows does not.
  // Prefer ORFs whose third position is the most GC-rich one.
  vector<uint8_t> good(orfs.size(), 1);
  if (frame_filter) {
    for (size_t k = 0; k < orfs.size(); k++) {
      const O& o = orfs[k];
      const uint8_t* s = cs[o.c]->s[o.st].data();
      long n[3] = {0, 0, 0}, g[3] = {0, 0, 0};
      for (int i = o.a; i + 2 <= o.b; i++) {
        int ph = (i - o.a) % 3;
        uint8_t x = s[i];
        if (x >= 4) continue;
        n[ph]++;
        if (x == 1 || x == 2) g[ph]++;
      }
      double f[3];
      for (int ph = 0; ph < 3; ph++) f[ph] = n[ph] ? (double)g[ph] / n[ph] : 0;
      good[k] = f[2] >= f[0] && f[2] >= f[1];
    }
  }
  // passing ORFs are placed first, the others fill the remaining space
  for (size_t k = 0; k < orfs.size(); k++) orfs[k].good = good[k];
  sort(orfs.begin(), orfs.end(), [](const O& x, const O& y) {
    if (x.good != y.good) return x.good > y.good;
    return x.b - x.a > y.b - y.a;
  });
  out.assign(cs.size(), {});
  // occupancy per contig via sorted interval lists (simple vector of bool)
  vector<vector<uint8_t>> occ(cs.size());
  for (size_t ci = 0; ci < cs.size(); ci++) occ[ci].assign(cs[ci]->L, 0);
  long covered = 0;
  for (const O& o : orfs) {
    if (covered > total * 0.5) break;
    int ov = 0;
    for (int p = o.lf; p <= o.rf; p++) ov += occ[o.c][p];
    if (ov > 60) continue;
    for (int p = o.lf; p <= o.rf; p++) occ[o.c][p] = 1;
    covered += o.rf - o.lf + 1;
    Gene g;
    g.a = o.a;
    g.b = o.b;
    g.w = g.llr = g.ss = 0;
    g.strand = (uint8_t)o.st;
    g.type = 0;
    g.open3 = (uint8_t)o.open3;
    out[o.c].push_back(g);
  }
}

static void train_coding(Model& M, const vector<Contig*>& cs, const vector<vector<Gene>>& genes,
                         double min_llr) {
  M.cod.init(M.K, 3);
  for (size_t ci = 0; ci < cs.size(); ci++)
    for (const Gene& g : genes[ci]) {
      if (g.type == 3 && false) continue;
      if (g.llr < min_llr) continue;
      add_gene_counts(M.cod, *cs[ci], g);
    }
  M.cod.finalize(P.alpha);
  M.make_D();
}

// Learn the ribosome-binding motif by EM (one or zero occurrence per
// upstream window of a confident gene start), then calibrate its score on
// chosen starts against the other start codons of the same ORFs.
static void train_pwm(Model& M, const vector<Contig*>& cs, const vector<vector<Gene>>& genes) {
  struct Site { const uint8_t* s; int a; };
  vector<Site> tru, alt;
  for (size_t ci = 0; ci < cs.size(); ci++) {
    const Contig& c = *cs[ci];
    for (const Gene& g : genes[ci]) {
      if (g.type == 3 || g.llr < 10) continue;
      const uint8_t* s = c.s[g.strand].data();
      if (g.a - SP_MAX - MW >= 0) tru.push_back({s, g.a});
      int e = g.open3 ? g.b + 1 : g.b - 2;
      for (int i = e - 3; i >= 0; i -= 3) {
        int cd = codon_at(s, i);
        if (M.code.stop[cd]) break;
        if (i != g.a && M.code.start[cd] && e - i >= P.minlen && i - SP_MAX - MW >= 0) alt.push_back({s, i});
      }
    }
  }
  if (tru.size() < 40 || alt.size() < 40) return;
  // background base composition of the upstream windows of all candidates
  double bgc[4] = {1, 1, 1, 1};
  if (!P.pwm_bg_true)
    for (auto& x : alt)
      for (int p = x.a - SP_MAX - MW; p < x.a; p++)
        if (x.s[p] < 4) bgc[x.s[p]] += 1;
  for (auto& x : tru)
    for (int p = x.a - SP_MAX - MW; p < x.a; p++)
      if (x.s[p] < 4) bgc[x.s[p]] += 1;
  double bt = bgc[0] + bgc[1] + bgc[2] + bgc[3];
  double bg[4];
  for (int b = 0; b < 4; b++) bg[b] = bgc[b] / bt;
  // seed: the 6-mer most enriched in chosen-start windows
  int nk = POW4[MW];
  vector<double> ct(nk, 0), ca(nk, 0);
  auto count_kmers = [&](const vector<Site>& v, vector<double>& cnt) {
    vector<int> seen;
    for (auto& x : v) {
      seen.clear();
      for (int sp = SP_MIN; sp <= SP_MAX; sp++) {
        int p = x.a - sp - MW, code = 0;
        bool ok = true;
        for (int j = 0; j < MW; j++) {
          if (x.s[p + j] >= 4) { ok = false; break; }
          code = code * 4 + x.s[p + j];
        }
        if (ok) seen.push_back(code);
      }
      sort(seen.begin(), seen.end());
      seen.erase(unique(seen.begin(), seen.end()), seen.end());
      for (int k : seen) cnt[k] += 1;
    }
  };
  count_kmers(tru, ct);
  count_kmers(alt, ca);
  // seeds: most enriched 6-mers by total gain and by ratio among frequent ones
  vector<pair<double, int>> by_gain, by_ratio;
  for (int k = 0; k < nk; k++) {
    double ft = (ct[k] + 0.5) / tru.size(), fa = (ca[k] + 0.5) / alt.size();
    double lr = log(ft / fa);
    if (lr <= 0) continue;
    by_gain.push_back({ct[k] * lr, k});
    if (ct[k] >= 0.03 * tru.size()) by_ratio.push_back({lr, k});
  }
  sort(by_gain.rbegin(), by_gain.rend());
  sort(by_ratio.rbegin(), by_ratio.rend());
  vector<int> seeds;
  for (size_t i = 0; i < by_gain.size() && i < 4; i++) seeds.push_back(by_gain[i].second);
  for (size_t i = 0; i < by_ratio.size() && i < 4; i++) seeds.push_back(by_ratio[i].second);
  // canonical Shine-Dalgarno core (complement of the 16S rRNA 3' end) as an
  // extra seed: AGGAGG
  seeds.push_back(((((0 * 4 + 2) * 4 + 2) * 4 + 0) * 4 + 2) * 4 + 2);
  sort(seeds.begin(), seeds.end());
  seeds.erase(unique(seeds.begin(), seeds.end()), seeds.end());
  if (seeds.empty()) return;
  StartModel& sm = M.sm;
  StartModel best_sm = sm;
  double best_kl = -1, best_lam = 0;
  double best_prob[MW][4];
  for (int seed : seeds) {
    double prob[MW][4];
    for (int j = 0; j < MW; j++) {
      int b = (seed / POW4[MW - 1 - j]) % 4;
      for (int x = 0; x < 4; x++) prob[j][x] = x == b ? 0.7 : 0.1;
    }
    double prior[NSP];
    for (int k = 0; k < NSP; k++) prior[k] = 1.0 / NSP;
    double lam = 0.5;
    vector<double> z(NSP);
    for (int it = 0; it < 25; it++) {
      double cnt[MW][4];
      for (int j = 0; j < MW; j++)
        for (int x = 0; x < 4; x++) cnt[j][x] = 0.25;
      double pc[NSP];
      for (int k = 0; k < NSP; k++) pc[k] = 0.5;
      double lsum = 0;
      for (auto& x : tru) {
        double tot = 0;
        for (int sp = SP_MIN; sp <= SP_MAX; sp++) {
          int p = x.a - sp - MW;
          double lr = prior[sp - SP_MIN];
          for (int j = 0; j < MW; j++) {
            uint8_t b = x.s[p + j];
            lr *= b < 4 ? prob[j][b] / bg[b] : 0.0;
          }
          z[sp - SP_MIN] = lam * lr;
          tot += lam * lr;
        }
        double den = tot + (1 - lam);
        for (int sp = SP_MIN; sp <= SP_MAX; sp++) {
          double w = z[sp - SP_MIN] / den;
          if (w <= 0) continue;
          int p = x.a - sp - MW;
          for (int j = 0; j < MW; j++) {
            uint8_t b = x.s[p + j];
            if (b < 4) cnt[j][b] += w;
          }
          pc[sp - SP_MIN] += w;
          lsum += w;
        }
      }
      for (int j = 0; j < MW; j++) {
        double t = cnt[j][0] + cnt[j][1] + cnt[j][2] + cnt[j][3];
        for (int x = 0; x < 4; x++) prob[j][x] = cnt[j][x] / t;
      }
      double t = 0;
      for (int k = 0; k < NSP; k++) t += pc[k];
      for (int k = 0; k < NSP; k++) prior[k] = pc[k] / t;
      lam = min(0.95, max(0.05, lsum / tru.size()));
    }
    StartModel tsm = sm;
    for (int j = 0; j < MW; j++)
      for (int x = 0; x < 4; x++) tsm.pwm[j][x] = (float)log(prob[j][x] / bg[x]);
    for (int k = 0; k < NSP; k++) tsm.sp_lp[k] = (float)log(prior[k]);
    // calibrate: bins from quantiles of chosen-start scores
    vector<float> rt, ra;
    for (auto& x : tru) rt.push_back(pwm_raw(tsm, x.s, x.a));
    for (auto& x : alt) ra.push_back(pwm_raw(tsm, x.s, x.a));
    vector<float> srt = rt;
    sort(srt.begin(), srt.end());
    for (int b = 0; b < RB_NB - 1; b++) tsm.rb_cut[b] = srt[(size_t)((b + 1) * srt.size() / RB_NB)];
    double nt[RB_NB], na[RB_NB];
    for (int b = 0; b < RB_NB; b++) nt[b] = na[b] = 1.0;
    for (float r : rt) nt[rb_bin(tsm, r)] += 1;
    for (float r : ra) na[rb_bin(tsm, r)] += 1;
    double st = 0, sa = 0;
    for (int b = 0; b < RB_NB; b++) { st += nt[b]; sa += na[b]; }
    double kl = 0;
    for (int b = 0; b < RB_NB; b++) {
      tsm.rb_w[b] = (float)log((nt[b] / st) / (na[b] / sa));
      kl += nt[b] / st * tsm.rb_w[b];
    }
    if (kl > best_kl) {
      best_kl = kl;
      best_sm = tsm;
      best_lam = lam;
      memcpy(best_prob, prob, sizeof prob);
    }
  }
  sm = best_sm;
  double lam = best_lam;
  double (*prob)[4] = best_prob;
  // keep the motif only if it looks like a ribosome-binding site: purine-rich
  // with G (anti-Shine-Dalgarno pairing); otherwise it mostly re-learns the
  // A/T richness of 5' leaders that the positional model already covers
  int ng = 0, npur = 0;
  for (int j = 0; j < MW; j++) {
    int bb = 0;
    for (int x = 1; x < 4; x++)
      if (prob[j][x] > prob[j][bb]) bb = x;
    if (bb == 2) ng++;
    if (bb == 0 || bb == 2) npur++;
  }
  bool sd_like = ng >= 2 && npur >= 5;
  sm.use_pwm = sd_like || P.pwm_gate == 0;
  if (P.verbose > 1) {
    fprintf(stderr, "RBS motif (lambda %.2f):", lam);
    for (int j = 0; j < MW; j++) {
      int bb = 0;
      for (int x = 1; x < 4; x++)
        if (prob[j][x] > prob[j][bb]) bb = x;
      fprintf(stderr, " %c%.2f", "ACGT"[bb], prob[j][bb]);
    }
    fprintf(stderr, " | sd_like %d kl %.3f weights", (int)sd_like, best_kl);
    for (int b = 0; b < RB_NB; b++) fprintf(stderr, " %.2f", sm.rb_w[b]);
    fprintf(stderr, "\n");
  }
}

static void train_start(Model& M, const vector<Contig*>& cs, const vector<vector<Gene>>& genes) {
  // true starts vs all start codons in the same ORFs
  double tc[3] = {0, 0, 0}, ac[3] = {0, 0, 0};
  double tp[NPOS][4], apc[NPOS][4];
  memset(tp, 0, sizeof tp);
  memset(apc, 0, sizeof apc);
  vector<double> tr(RBS_BINS * 256, 0.0), ar(RBS_BINS * 256, 0.0);
  double ntrue = 0, nall = 0;
  vector<uint8_t> seen(RBS_BINS * 256);
  auto add_ctx = [&](const uint8_t* s, int L, int a, double (*pc)[4], vector<double>& rc) {
    for (int k = 0; k < UPW; k++) {
      int p = a - UPW + k;
      if (p >= 0 && s[p] < 4) pc[k][s[p]] += 1;
    }
    for (int k = 0; k < DNW; k++) {
      int p = a + 3 + k;
      if (p < L && s[p] < 4) pc[UPW + k][s[p]] += 1;
    }
    fill(seen.begin(), seen.end(), 0);
    for (int sp = 3; sp <= 15; sp++) {
      int p = a - sp - RBS_K;
      if (p < 0) break;
      int code = 0;
      bool ok = true;
      for (int j = 0; j < RBS_K; j++) {
        uint8_t x = s[p + j];
        if (x >= 4) { ok = false; break; }
        code = code * 4 + x;
      }
      if (!ok) continue;
      int key = rbs_bin(sp) * 256 + code;
      if (!seen[key]) { seen[key] = 1; rc[key] += 1; }
    }
  };
  for (size_t ci = 0; ci < cs.size(); ci++) {
    const Contig& c = *cs[ci];
    for (const Gene& g : genes[ci]) {
      if (g.type == 3) continue;
      if (g.llr < 10) continue;
      const uint8_t* s = c.s[g.strand].data();
      tc[g.type] += 1;
      ntrue += 1;
      add_ctx(s, c.L, g.a, tp, tr);
      // other starts in the ORF: walk upstream from the stop
      int e = g.open3 ? g.b + 1 : g.b - 2;
      for (int i = e - 3; i >= 0; i -= 3) {
        int cd = codon_at(s, i);
        if (M.code.stop[cd]) break;
        if (M.code.start[cd]) {
          int t = start_type(cd);
          if (e - i < P.minlen) continue;
          ac[t] += 1;
          nall += 1;
          add_ctx(s, c.L, i, apc, ar);
        }
      }
    }
  }
  if (ntrue < 20) return;
  {
    // shrink the start-codon usage of chosen starts towards a generic
    // ATG > GTG > TTG prior so that small genomes do not over-fit
    const double q[3] = {0.80, 0.12, 0.08};
    const double m = P.type_prior;
    for (int t = 0; t < 3; t++) {
      double pt = (tc[t] + 1 + m * q[t]) / (ntrue + 3 + m), pa = (ac[t] + 1) / (nall + 3);
      M.sm.type_w[t] = (float)log(pt / pa);
    }
  }
  for (int k = 0; k < NPOS; k++) {
    double st = 0, sa = 0;
    for (int x = 0; x < 4; x++) { st += tp[k][x]; sa += apc[k][x]; }
    for (int x = 0; x < 4; x++) {
      double pt = (tp[k][x] + 1) / (st + 4), pa = (apc[k][x] + 1) / (sa + 4);
      M.sm.pos_w[k][x] = (float)log(pt / pa);
    }
  }
  M.sm.use_pos = true;
  for (int b = 0; b < RBS_BINS; b++)
    for (int code = 0; code < 256; code++) {
      int key = b * 256 + code;
      double pt = (tr[key] + 2) / (ntrue + 4), pa = (ar[key] + 2) / (nall + 4);
      double v = log(pt / pa);
      M.sm.rbs_w[b][code] = (float)(v > 0 ? v : 0);
    }
  M.sm.use_rbs = true;
  if (P.pwm_scale != 0) train_pwm(M, cs, genes);
}

static double predict_all(const vector<Contig*>& cs, const Model& M, vector<vector<Gene>>& genes, int nthreads) {
  genes.assign(cs.size(), {});
  vector<double> sc(cs.size(), 0.0);
  parallel_for((int)cs.size(), nthreads, [&](int i, int) { sc[i] = predict_contig(*cs[i], M, genes[i]); });
  double t = 0;
  for (double x : sc) t += x;
  return t;
}

// Stop codon with the following base: predicted genes against the ends of
// all ORFs of at least the minimum gene length.
static void train_stop(Model& M, const vector<Contig*>& cs, const vector<vector<Gene>>& genes) {
  vector<double> cg(256, 1.0), ca(256, 1.0);
  double ng = 256, na = 256;
  for (size_t ci = 0; ci < cs.size(); ci++) {
    const Contig& c = *cs[ci];
    for (const Gene& g : genes[ci]) {
      if (g.open3) continue;
      const uint8_t* s = c.s[g.strand].data();
      int e = g.b - 2;
      int cd = codon_at(s, e);
      int nx = e + 3 < c.L ? s[e + 3] : 4;
      if (cd < 64 && nx < 4) { cg[cd * 4 + nx] += 1; ng += 1; }
    }
    for (int st = 0; st < 2; st++) {
      const uint8_t* s = c.s[st].data();
      for (int f = 0; f < 3; f++) {
        int last = f;
        for (int i = f; i + 2 < c.L; i += 3) {
          int cd = codon_at(s, i);
          if (!M.code.stop[cd]) continue;
          if (i + 3 - last >= P.minlen && i + 3 < c.L && s[i + 3] < 4) {
            ca[cd * 4 + s[i + 3]] += 1;
            na += 1;
          }
          last = i + 3;
        }
      }
    }
  }
  for (int k = 0; k < 256; k++) M.stop_w[k] = (float)log((cg[k] / ng) / (ca[k] / na));
  M.use_stop = true;
}

static void train_model(Model& M, const vector<Contig*>& cs, const Code& code, int nthreads, bool frame_filter) {
  M.code = code;
  train_background(M, cs);
  vector<vector<Gene>> genes;
  initial_genes(cs, code, genes, frame_filter);
  train_coding(M, cs, genes, -1e30);
  for (int it = 0; it < P.iters; it++) {
    predict_all(cs, M, genes, nthreads);
    if (P.verbose > 1) {
      long n = 0;
      for (auto& v : genes) n += v.size();
      fprintf(stderr, "iter %d: %ld genes\n", it, n);
    }
    if (P.bg_w != 1.0) train_background(M, cs, &genes);
    train_coding(M, cs, genes, P.train_min_llr);
    train_start(M, cs, genes);
    if (P.stop_scale != 0) train_stop(M, cs, genes);
  }
}

static bool g_meta_mode = false;
static int choose_K(long total) {
  if (P.K > 0) return min(P.K, g_KI);
  if (total < 75000) return 2;
  if (total < (g_meta_mode ? P.meta_k4 : 1500000)) return 3;
  if (total < P.k5_len) return 4;
  return 5;
}

struct Fit {
  Model M;
  vector<vector<Gene>> genes;
  double score = 0;
  int mask = 7;
};

// Mean in-frame coding LLR of the 120 nt after each stop type (TAA, TAG, TGA)
// of the predicted genes.
static void continuation(const vector<Contig*>& cs, const Fit& f, double mu[3], long cnt[3]) {
  double sum[3] = {0, 0, 0};
  for (int t = 0; t < 3; t++) cnt[t] = 0;
  const int tot = OFF[g_KI + 1];
  for (size_t ci = 0; ci < cs.size(); ci++) {
    const Contig& c = *cs[ci];
    for (const Gene& g : f.genes[ci]) {
      if (g.open3) continue;
      const uint8_t* s = c.s[g.strand].data();
      int cd = codon_at(s, g.b - 2);
      int t = cd == C_TAA ? 0 : cd == C_TAG ? 1 : cd == C_TGA ? 2 : -1;
      if (t < 0 || g.b + 120 >= c.L) continue;
      double v = 0;
      for (int i = g.b + 1; i <= g.b + 120; i++) {
        int j = c.idx[g.strand][i];
        if (j >= 0) v += f.M.D[(size_t)((i - g.a) % 3) * tot + j];
      }
      sum[t] += v;
      cnt[t]++;
    }
  }
  for (int t = 0; t < 3; t++) mu[t] = cnt[t] ? sum[t] / cnt[t] : 0;
}

// Train with the standard code and with TGA or TAG read as sense; keep an
// alternative code only when the standard-code genes run on in frame past
// that stop codon and the alternative model scores higher.
static void fit_codes(const vector<Contig*>& cs, int nthreads, Fit& best, vector<Fit>* alts = nullptr) {
  long total = 0;
  for (auto* c : cs) total += c->L;
  vector<int> masks;
  if (P.force_code) masks.push_back(P.force_code);
  else masks = {7, 3, 5};
  int nm = (int)masks.size();
  // GC-rich input: also train from a GC-frame filtered start set and keep
  // whichever converges to the higher total score
  double gsum = 0;
  for (auto* c : cs) gsum += c->gc * c->L;
  double ggc = total > 0 ? gsum / total : 0.5;
  int nv = (P.frame_filter == 1 && ggc > 0.55) ? 2 : 1;
  vector<Fit> runs(nm * nv);
  int per = max(1, nthreads / (nm * nv));
  parallel_for(nm * nv, nthreads, [&](int r, int) {
    int m = r / nv, v = r % nv;
    bool ff = nv == 2 ? v == 1 : P.frame_filter == 2;
    runs[r].mask = masks[m];
    runs[r].M.K = choose_K(total);
    train_model(runs[r].M, cs, make_code(masks[m]), per, ff);
    runs[r].score = predict_all(cs, runs[r].M, runs[r].genes, per);
  });
  vector<Fit> fits(nm);
  for (int m = 0; m < nm; m++) {
    int bv = 0;
    for (int v = 1; v < nv; v++)
      if (runs[m * nv + v].score > runs[m * nv + bv].score) bv = v;
    if (P.verbose && nv > 1)
      fprintf(stderr, "mask %d: plain start %.1f, GC-frame start %.1f\n", masks[m], runs[m * nv].score, runs[m * nv + 1].score);
    fits[m] = std::move(runs[m * nv + bv]);
  }
  int bi = 0;
  if (nm > 1) {
    double mu[3];
    long cnt[3];
    continuation(cs, fits[0], mu, cnt);
    if (P.verbose)
      fprintf(stderr, "continuation: TAA %.2f (%ld) TAG %.2f (%ld) TGA %.2f (%ld)\n", mu[0], cnt[0], mu[1], cnt[1], mu[2], cnt[2]);
    for (int m = 1; m < nm; m++) {
      int t = masks[m] == 3 ? 2 : masks[m] == 5 ? 1 : -1;
      if (P.verbose) fprintf(stderr, "mask %d score %.1f\n", masks[m], fits[m].score);
      if (t < 0 || cnt[t] < 8) continue;
      double so = 0;
      long no = 0;
      for (int u = 0; u < 3; u++)
        if (u != t && cnt[u] >= 3) { so += mu[u]; no++; }
      if (!no) continue;
      double other = so / no;
      // a whole genome must show a clear effect; a GC window of a mixture
      // (alts given) only offers the alternative model to its contigs, and
      // its signal is diluted by contigs of other genomes
      double need = alts ? 0.35 : 0.6;
      bool recoded = mu[t] - other > need * fabs(other);
      if (P.verbose) fprintf(stderr, "mask %d: recoded %d (%.2f vs %.2f)\n", masks[m], (int)recoded, mu[t], other);
      if (alts && P.meta_all_codes) {
        alts->push_back(fits[m]);
        continue;
      }
      if (recoded && fits[m].score > fits[0].score) {
        if (fits[m].score > fits[bi].score) bi = m;
        if (alts) alts->push_back(fits[m]);
      }
    }
    if (P.verbose) fprintf(stderr, "chosen stop mask %d (score %.1f vs std %.1f)\n", masks[bi], fits[bi].score, fits[0].score);
  }
  if (alts && bi != 0) {
    // the standard-code model stays available as an alternative
    for (auto& f : *alts)
      if (f.mask == fits[bi].mask) f = fits[0];
  }
  best = std::move(fits[bi]);
}

// Many short contigs: a mixture of genomes is likely.
static bool is_mixed_input(const vector<Contig*>& cs, long total) {
  if (cs.size() < 30 || total < 300000) return false;
  vector<int> L;
  for (auto* c : cs) L.push_back(c->L);
  sort(L.rbegin(), L.rend());
  long acc = 0;
  int n50 = 0;
  for (int x : L) {
    acc += x;
    if (acc * 2 >= total) { n50 = x; break; }
  }
  if (n50 >= 50000) return false;
  if (total >= 5000000) return true;
  // a fragmented single genome has a narrow contig GC spread
  double sw = 0, sm = 0, sv = 0;
  for (auto* c : cs)
    if (c->acgt >= 2000) { sw += c->acgt; sm += c->acgt * c->gc; }
  if (sw <= 0) return true;
  sm /= sw;
  for (auto* c : cs)
    if (c->acgt >= 2000) sv += c->acgt * (c->gc - sm) * (c->gc - sm);
  double sd = sqrt(sv / sw);
  if (P.verbose) fprintf(stderr, "contig GC sd %.4f\n", sd);
  return sd >= 0.03;
}

// Metagenome mode: self-trained models per GC window (with an alternative
// genetic code where the window shows one), then each contig takes the model
// whose gene set scores best; models are retrained on the contigs that chose
// them and contigs choose again.
static void run_meta(const vector<Contig*>& cs, vector<vector<Gene>>& genes) {
  const double step = P.bin_step, half = P.bin_half;
  const double lo = 0.15;
  const int nb = (int)((0.85 - lo) / step) + 1;
  struct Cand { Fit fit; double center; bool winner; };
  vector<vector<int>> binidx(nb);
  vector<int> todo;
  for (int b = 0; b < nb; b++) {
    double center = lo + step * b;
    long tot = 0;
    for (size_t i = 0; i < cs.size(); i++)
      if (fabs(cs[i]->gc - center) <= half) { binidx[b].push_back((int)i); tot += cs[i]->L; }
    if (tot >= P.meta_min_bin) todo.push_back(b);
  }
  if (todo.empty()) {
    Fit f;
    fit_codes(cs, P.threads, f);
    genes = f.genes;
    return;
  }
  vector<vector<Cand>> per(todo.size());
  parallel_for((int)todo.size(), P.threads, [&](int k, int) {
    int b = todo[k];
    vector<Contig*> sub;
    for (int i : binidx[b]) sub.push_back(cs[i]);
    Fit f;
    vector<Fit> alts;
    fit_codes(sub, 1, f, &alts);
    double center = lo + step * b;
    if (P.verbose) fprintf(stderr, "bin %.3f: %zu contigs, mask %d, %zu alternatives\n", center, sub.size(), f.mask, alts.size());
    per[k].push_back({std::move(f), center, true});
    for (auto& x : alts) per[k].push_back({std::move(x), center, false});
  });
  vector<Cand> models;
  for (auto& v : per)
    for (auto& x : v) models.push_back(std::move(x));
  int nmod = (int)models.size();
  vector<int> choice(cs.size(), -1);
  genes.assign(cs.size(), {});
  auto assign = [&]() {
    parallel_for((int)cs.size(), P.threads, [&](int i, int) {
      vector<pair<double, int>> near;
      for (int m = 0; m < nmod; m++) near.push_back({fabs(cs[i]->gc - models[m].center), m});
      sort(near.begin(), near.end());
      double gc = cs[i]->gc;
      double lim = near[0].first + P.meta_win + P.meta_win_noise * sqrt(gc * (1 - gc) / max(1, cs[i]->L));
      double bs = -1e30;
      vector<Gene> g;
      for (auto& pr : near) {
        if (pr.first > lim) break;
        double sc = predict_contig(*cs[i], models[pr.second].fit.M, g);
        if (P.meta_bgsel > 0) {
          // background log-likelihood of the contig under this model
          const Model& Mm = models[pr.second].fit.M;
          int tot = OFF[g_KI + 1];
          double ll = 0;
          for (int ii = 0; ii < cs[i]->L; ii++) {
            int j = cs[i]->idx[0][ii];
            if (j >= 0) ll += Mm.bgD[j];
          }
          (void)tot;
          sc += P.meta_bgsel * ll;
        }
        // an alternative genetic code has to earn its place on each contig
        if (models[pr.second].fit.mask != 7) sc -= P.alt_margin;
        // a model that lost its window's genetic-code test (the standard
        // code where the window reads a stop as sense) must win clearly
        if (!models[pr.second].winner) sc -= P.demote_margin;
        if (P.meta_gc_pen > 0) {
          double sdv = sqrt(gc * (1 - gc) / max(1, cs[i]->L)) + 0.015;
          double z = pr.first / sdv;
          sc -= P.meta_gc_pen * z * z;
        }
        if (sc > bs) { bs = sc; genes[i] = g; choice[i] = pr.second; }
      }
    });
  };
  assign();
  if (P.verbose > 1)
    for (size_t i = 0; i < cs.size(); i++)
      if (choice[i] >= 0)
        fprintf(stderr, "CHOICE\t%s\t%.3f\t%.3f\t%d\n", cs[i]->name.c_str(), cs[i]->gc, models[choice[i]].center, models[choice[i]].fit.mask);
  for (int round = 0; round < P.meta_rounds; round++) {
    // retrain each model on the contigs that chose it
    vector<vector<Contig*>> sub(nmod);
    vector<vector<vector<Gene>>> sg(nmod);
    vector<long> tot(nmod, 0);
    for (size_t i = 0; i < cs.size(); i++) {
      int m = choice[i];
      if (m < 0) continue;
      sub[m].push_back(cs[i]);
      sg[m].push_back(genes[i]);
      tot[m] += cs[i]->L;
    }
    parallel_for(nmod, P.threads, [&](int m, int) {
      if (tot[m] < P.meta_min_bin) return;
      Model& M = models[m].fit.M;
      M.K = choose_K(tot[m]);
      train_background(M, sub[m]);
      train_coding(M, sub[m], sg[m], 0.0);
      train_start(M, sub[m], sg[m]);
    });
    assign();
  }
}

// ---------------------------------------------------------------- output
static void write_gff(const char* path, const vector<Contig>& cs, const vector<vector<Gene>>& genes) {
  FILE* fp = fopen(path, "w");
  if (!fp) { perror("open output"); exit(1); }
  fprintf(fp, "##gff-version 3\n");
  long id = 0;
  for (size_t ci = 0; ci < cs.size(); ci++) {
    const Contig& c = cs[ci];
    vector<pair<int, const Gene*>> v;
    for (const Gene& g : genes[ci]) {
      int lf = g.strand == 0 ? g.a : c.L - 1 - g.b;
      v.push_back({lf, &g});
    }
    sort(v.begin(), v.end(), [](const pair<int, const Gene*>& x, const pair<int, const Gene*>& y) { return x.first < y.first; });
    for (auto& pg : v) {
      const Gene& g = *pg.second;
      int lf, rf;
      if (g.strand == 0) { lf = g.a; rf = g.b; }
      else { lf = c.L - 1 - g.b; rf = c.L - 1 - g.a; }
      if (lf < 0 || rf >= c.L || lf > rf || (rf - lf + 1) % 3 != 0) continue;  // never emit an invalid row
      if (g.open3) {
        // a gene running off the contig end is ignored by the scorer only if
        // its last codon is not a standard stop; under a recoded genetic code
        // it could be one, so such a row is dropped
        int cd = codon_at(c.s[g.strand].data(), g.b - 2);
        if (cd == C_TAA || cd == C_TAG || cd == C_TGA) continue;
      }
      id++;
      const char* p5 = g.type == 3 ? "1" : "0";
      const char* p3 = g.open3 ? "1" : "0";
      fprintf(fp, "%s\tgenecaller\tCDS\t%d\t%d\t%.2f\t%c\t0\tID=gc_%ld;partial=%s%s;llr=%.2f;ss=%.2f\n",
              c.name.c_str(), lf + 1, rf + 1, g.w, g.strand == 0 ? '+' : '-', id, p5, p3, g.llr, g.ss);
    }
  }
  fclose(fp);
}

// ---------------------------------------------------------------- main
int main(int argc, char** argv) {
  if (argc < 3) {
    fprintf(stderr, "usage: genecaller <genome.fna> <out.gff3> [threads] [key=value ...]\n");
    return 2;
  }
  init_tables();
  if (argc >= 4) P.threads = max(1, atoi(argv[3]));
  for (int i = 4; i < argc; i++) {
    string kv = argv[i];
    size_t eq = kv.find('=');
    if (eq == string::npos) continue;
    string k = kv.substr(0, eq);
    double v = atof(kv.c_str() + eq + 1);
    if (k == "K") P.K = (int)v;
    else if (k == "alpha") P.alpha = v;
    else if (k == "minlen") P.minlen = (int)v;
    else if (k == "minlen_edge") P.minlen_edge = (int)v;
    else if (k == "ovl_same") P.ovl_same = (int)v;
    else if (k == "ovl_conv") P.ovl_conv = (int)v;
    else if (k == "ovl_div") P.ovl_div = (int)v;
    else if (k == "gene_pen") P.gene_pen = v;
    else if (k == "edge_bonus") P.edge_bonus = v;
    else if (k == "iters") P.iters = (int)v;
    else if (k == "verbose") P.verbose = (int)v;
    else if (k == "code") P.force_code = (int)v;
    else if (k == "dump") P.dump = (int)v;
    else if (k == "bgK") P.bgK = (int)v;
    else if (k == "meta") P.meta = (int)v;
    else if (k == "meta_min_bin") P.meta_min_bin = (long)v;
    else if (k == "meta_cands") P.meta_cands = (int)v;
    else if (k == "meta_rounds") P.meta_rounds = (int)v;
    else if (k == "frame_filter") P.frame_filter = (int)v;
    else if (k == "short_pen") P.short_pen = v;
    else if (k == "short_len") P.short_len = (int)v;
    else if (k == "short_pen_big") P.short_pen_big = v;
    else if (k == "bg_w") P.bg_w = v;
    else if (k == "type_scale") P.type_scale = v;
    else if (k == "pos_scale") P.pos_scale = v;
    else if (k == "rbs_scale") P.rbs_scale = v;
    else if (k == "pwm_scale") P.pwm_scale = v;
    else if (k == "pos_up") P.pos_up = (int)v;
    else if (k == "pos_dn") P.pos_dn = min(DNW, (int)v);
    else if (k == "start_beta") P.start_beta = v;
    else if (k == "ovl14_bonus") P.ovl14_bonus = v;
    else if (k == "junction_bonus") P.junction_bonus = v;
    else if (k == "type_prior") P.type_prior = v;
    else if (k == "n_break") P.n_break = (int)v;
    else if (k == "meta_win") P.meta_win = v;
    else if (k == "meta_win_noise") P.meta_win_noise = v;
    else if (k == "alt_margin") P.alt_margin = v;
    else if (k == "meta_gc_pen") P.meta_gc_pen = v;
    else if (k == "meta_bgsel") P.meta_bgsel = v;
    else if (k == "demote_margin") P.demote_margin = v;
    else if (k == "open5_bonus") P.open5_bonus = v;
    else if (k == "open3_bonus") P.open3_bonus = v;
    else if (k == "pwm_bg_true") P.pwm_bg_true = (int)v;
    else if (k == "len_bonus") P.len_bonus = v;
    else if (k == "rescue") P.rescue = v;
    else if (k == "rescue_ovl") P.rescue_ovl = (int)v;
    else if (k == "rescue_small") P.rescue_small = v;
    else if (k == "rescue_slope") P.rescue_slope = v;
    else if (k == "train_min_llr") P.train_min_llr = v;
    else if (k == "stop_scale") P.stop_scale = v;
    else if (k == "meta_k4") P.meta_k4 = (long)v;
    else if (k == "k5_len") P.k5_len = (long)v;
    else if (k == "bin_step") P.bin_step = v;
    else if (k == "pwm_gate") P.pwm_gate = (int)v;
    else if (k == "ovl_pen") P.ovl_pen = v;
    else if (k == "meta_all_codes") P.meta_all_codes = (int)v;
    else if (k == "bin_half") P.bin_half = v;
    else if (k == "rescue_max_len") P.rescue_max_len = (long)v;
    else if (k == "rescue_minlen") P.rescue_minlen = (int)v;
  }
  vector<Contig> contigs;
  if (!read_fasta(argv[1], contigs)) {
    fprintf(stderr, "cannot read %s\n", argv[1]);
    return 1;
  }
  for (auto& c : contigs) build_index(c, g_KI);
  vector<Contig*> cs;
  for (auto& c : contigs)
    if (c.L > 0) cs.push_back(&c);
  long total = 0;
  for (auto* c : cs) total += c->L;
  vector<vector<Gene>> out(contigs.size());
  if (!cs.empty()) {
    bool meta = P.meta >= 0 ? P.meta == 1 : is_mixed_input(cs, total);
    if (P.verbose) fprintf(stderr, "total %ld contigs %zu meta %d\n", total, cs.size(), (int)meta);
    vector<vector<Gene>> genes;
    // small single genomes (phage-sized) are gene-dense: weak genes lying in
    // otherwise empty stretches get a second chance
    if (!meta && P.rescue < 0) P.rescue = total < P.rescue_max_len ? P.rescue_small : 0;
    // bacterial-sized single genomes: very short genes need more evidence
    if (P.short_pen < 0) P.short_pen = (!meta && total >= P.rescue_max_len) ? P.short_pen_big : 0;
    if (P.rescue < 0) P.rescue = 0;
    g_keep_floor = P.rescue > 0 ? P.rescue + max(0.0, P.rescue_slope) * 3000 : 0;
    g_meta_mode = meta;
    if (meta) run_meta(cs, genes);
    else {
      Fit f;
      fit_codes(cs, P.threads, f);
      genes = f.genes;
      if (P.dump) {
        g_dump_now = 1;
        vector<vector<Gene>> tmp;
        predict_all(cs, f.M, tmp, 1);
        g_dump_now = 0;
      }
    }
    for (size_t i = 0; i < cs.size(); i++) out[cs[i] - &contigs[0]] = genes[i];
  }
  long n_out = 0;
  for (auto& v : out) n_out += (long)v.size();
  if (n_out == 0) {
    // never hand back an empty annotation: report the longest open frame
    Code code = make_code(7);
    int bc = -1, blen = 0;
    Gene bg;
    for (size_t ci = 0; ci < contigs.size(); ci++) {
      const Contig& c = contigs[ci];
      for (int st = 0; st < 2; st++) {
        const uint8_t* s = c.s[st].data();
        for (int f = 0; f < 3; f++) {
          int begin = f, i = f;
          for (; i + 2 < c.L; i += 3) {
            if (code.stop[codon_at(s, i)]) {
              if (i + 3 - begin > blen) {
                blen = i + 3 - begin;
                bc = (int)ci;
                bg = Gene{begin, i + 2, 0, 0, 0, (uint8_t)st, 3, 0};
              }
              begin = i + 3;
            }
          }
          if (i - begin > blen) {
            blen = i - begin;
            bc = (int)ci;
            bg = Gene{begin, i - 1, 0, 0, 0, (uint8_t)st, 3, 1};
          }
        }
      }
    }
    if (bc >= 0) out[bc].push_back(bg);
  }
  write_gff(argv[2], contigs, out);
  return 0;
}
