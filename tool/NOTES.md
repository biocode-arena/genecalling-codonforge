# genecaller

A self-training prokaryotic gene finder written from scratch in C++17
(`src/genecaller.cpp`, one file, standard library only). `build.sh` compiles it
with g++ into `bin/genecaller`; `run.sh <genome.fna> <out.gff3> <threads>`
runs it. Everything it learns comes from the input sequence itself. No
sequences, proteins, models or annotations of any genome are embedded, and no
parameter was fitted on anything but the five dev items. CPU only; no GPU code.

## Pipeline

1. **Input.** FASTA, parsed like the official scorer: contig name = first
   word of the header, sequence lines trimmed at both ends (LF, CRLF or CR
   line ends). Bases other than ACGT (N, IUPAC codes) are unknown: they never
   form start or stop codons, contribute nothing to scores, and a codon with
   an unknown base breaks the reading frame like a contig end (a gene may
   start after it as a 5'-partial gene, none may end in it).
2. **Candidates.** For each contig, strand and frame, every open reading frame
   between two stop codons is enumerated. Each ATG/GTG/TTG in the ORF is a
   candidate start. If the ORF reaches the contig end without an upstream stop,
   the first full codon is also a candidate (a gene cut by the contig end,
   "partial 5'"). An ORF running off the 3' end without a stop is a 3'-partial
   candidate trimmed to whole codons. Minimum length: 90 nt.
3. **Coding model.** A three-periodic (codon-phase specific) interpolated
   Markov chain of order K over the bases of the gene, against a background
   interpolated Markov chain of the same order trained on the whole input
   (both strands). Interpolation: each order k estimate is
   `(count + a*P_{k-1}) / (n + a)` with a = 16. The coding score of a
   candidate is the summed log-likelihood ratio from its start to its stop,
   computed in one backward pass per ORF. K follows the amount of training
   sequence: 2 below 75 kb, 3 below 1.5 Mb (400 kb in metagenome mode), else
   4 (higher orders over-fit small genomes; measured on truncated dev
   genomes; order 5 was never better, even with stronger smoothing).
4. **Start model.** Log-odds of chosen starts against the other start codons
   of the same ORFs: start-codon type (weight x1.5), position-specific base
   composition of -20..-1 and +3..+11, a ribosome-binding-site table (4-mers
   in four spacer bins, enrichment clipped at zero, best hit taken), and a
   6-nt motif learned by EM (one-or-zero occurrence per upstream window,
   spacer 3-14 nt, seeds: the most enriched 6-mers plus the canonical
   Shine-Dalgarno core AGGAGG; the motif with the best true-vs-alternative
   discrimination is kept, its score is calibrated in 10 quantile bins). The
   motif is only used when its consensus is purine- and G-rich (SD-like); in
   genomes without SD it would re-learn A/T richness already covered.
   After the DP, each start is re-chosen within its ORF (keeping the overlap
   rules with the neighbouring genes) with a +1 bonus for a start codon that
   overlaps the stop codon of the upstream gene on the same strand by 1 or 4
   nt (TAATG / ATGA operon junctions).
5. **Gene selection.** Dynamic programming over all candidates of a contig
   (both strands) maximises the summed score `coding LLR + start score - 6`
   (genes cut by a contig end get +2.5 at the 5' end, +3 at the 3' end, as
   the edge itself is evidence that the gene continues).
   Consecutive genes may overlap by at most 60 nt on the same strand, 75 nt
   for convergent 3' ends and 30 nt for divergent 5' ends; containment is not
   allowed. Implemented as a sweep over coordinates with two Fenwick trees
   (prefix maxima keyed by the left end of the previous gene), O(n log n).
6. **Self-training.** The first coding model is trained on long ORFs
   (>= 300 nt, longest first, non-overlapping, up to half the genome). In a
   GC-rich input (> 55 % GC) a second run starts from long ORFs whose third
   codon position is their most GC-rich one (the frame bias of real genes,
   which shadow ORFs lack), and the run with the higher final score is kept.
   Then three rounds of predict -> retrain coding model and start model.
   Single genomes of >= 250 kb add a penalty of up to 4 for genes shorter
   than 180 nt (linear from 4 at 90 nt to 0 at 180 nt); very short ORFs were
   the main source of false positives on the dev bacteria.
   Small single genomes (< 250 kb, i.e. phages) are gene-dense: after a first
   DP pass, candidates that lie in stretches left empty by the first pass
   (at most 60 nt covered, length >= 150 nt) get +8 and the DP is rerun
   ("gap rescue"; +2-5 % recall on the dev phage and its GC-shifted and
   recoded variants at unchanged precision; it slightly hurts bacterial
   genomes, so it is limited to inputs below 250 kb, which in this benchmark
   are phages).
7. **Genetic code.** The standard code (stops TAA TAG TGA), TGA read as sense
   (codes 4 and 25) and TAG read as sense (as in many Crassvirales) are all
   trained. An alternative is kept only if (a) the genes predicted with the
   standard code run on in frame after that stop codon: the mean coding LLR of
   the 120 nt after their TGA (or TAG) stops exceeds the mean after the other
   stop types by more than 60 % of that mean's magnitude (35 % inside a GC
   window of a mixture, where the signal is diluted), with at least 8 such
   genes, and (b) the alternative model's total score is higher. On all test
   genomes the recoded ones score 0.85-1.3 and the standard ones at most 0.37
   (a 50 kb fragment of the archaeon).
8. **Mixed and short contigs (metagenome mode).** Used when there are >= 30
   contigs with N50 < 50 kb and either >= 5 Mb in total or a contig GC
   standard deviation >= 3 %. Contigs are pooled in overlapping GC windows
   (centres 0.15..0.84 in steps of 0.03, half width 0.045); every window with
   >= 150 kb gets its own self-trained model (with its own genetic-code test;
   an alternative-code model is kept next to the standard one). Each contig is
   then predicted with every model whose window centre is within 0.03 of the
   nearest centre to its GC and keeps the prediction with the highest DP
   score. Short contigs therefore borrow a model trained on many contigs of
   similar composition. Offering every genetic code to every contig was
   clearly worse (spurious read-through), so alternative codes are only
   offered where a window passes the code test; the standard-code model of
   such a window stays available to its contigs but must win by 1.5 nats (a
   recoded genome cut into short contigs otherwise loses ~3 % F1 to contigs
   that pick the standard code).
9. **Output.** GFF3, one CDS row per gene, coordinates including the stop
   codon; partial genes are trimmed to whole codons. Every row is checked
   (inside the contig, length a multiple of 3); a gene running off a contig
   end whose last codon happens to be a standard stop (possible under a
   recoded code) is dropped, since the scorer would count it. If nothing is
   predicted, the longest open frame is reported so the file is never empty.

`run.sh` falls back to a safe single-model run, then to a Python ORF reporter
(`fallback.py`), if the main run fails. No binary is shipped: `bin/` is
created by `build.sh` (g++ -O3, falling back to -O2 or another compiler), and
`run.sh` calls `build.sh` itself if the binary is missing. Both scripts are
POSIX-sh compatible and locate themselves through `$0`, so they work when
called with `bash`, `sh` or directly, from any working directory.

## Threads, time and memory

Training runs for the three genetic codes (and the two start sets of GC-rich
inputs) run in parallel threads, contigs are predicted in parallel, and in
metagenome mode the GC windows are trained in parallel; never more worker
threads than the `threads` argument. Output does not depend on the thread
count. Measured at 8 threads: dev items < 0.2 s; a 5.7 Mb genome about 1 s
and 340 MB; a 6.6 Mb GC-rich genome 1.5 s and 640 MB; 15 Mb of 1-30 kb
contigs 6.4 s and 210 MB (27 s on one thread); 7.5 Mb of 100-400 bp contigs
2 s; an 11.6 Mb GC-rich single contig 4.2 s and 920 MB.

## Development

All tuning used the five dev items plus synthetic items made from them by
`devtools/mkitems.py` (truncated genomes; 1-30 kb and 300-1500 bp fragments
mixed in random orientation), `devtools/gcshift.py` (genes recoded with
GC-rich synonymous codons to emulate a high-GC genome),
`devtools/recode.py` (TAG or TGA put in frame inside genes to emulate stop
codon reassignment) and `devtools/addsd.py` (Shine-Dalgarno motifs planted
upstream of starts, as the AT-rich dev bacteria have almost none). These
scripts live outside the tool directory; nothing derived from them is
embedded in the tool.

Results with the official scorer on the dev items (run through `run.sh`):
F1 0.982 / 0.996 / 0.983 / 0.933 / 0.857 for i01 (bacterium), i02 (archaeon),
i03 (code 4), i04 (40 kb phage), i05 (5 kb phage). Most remaining phage
misses are genes nested inside or overlapping another gene by > 60 nt, which
the DP does not allow. On 17 synthetic mixtures (1-30 kb and 300-1500 bp
fragments of 2-5 dev-derived genomes, including a code-4 genome) the mean F1
is 0.966; on the GC-shifted genomes 0.99-1.0.

The code was checked with AddressSanitizer/UndefinedBehaviorSanitizer and
ThreadSanitizer builds on the dev items and on adversarial inputs (empty
file, contigs of length 0-7, all-N contigs, CR/CRLF line ends, lowercase,
IUPAC codes, N runs, 30,000 tiny contigs, 12 Mb contigs); outputs were checked
for invalid and duplicate rows.

Commands used (from the work directory; `devtools/` and `scratch/` are
outside the tool and not needed to run it):

    bash genecaller/build.sh
    python3 devtools/eval.py                     # all dev items, official scorer
    python3 devtools/eval.py items=i04 K=3       # one item, parameter override
    python3 devtools/gcshift.py ../dev/mini/i01 scratch/synth/gc_i01 0.9
    python3 devtools/gcshift.py ../dev/mini/i01 scratch/synth/gcy_i01 1.3 0.8
    python3 devtools/recode.py ../dev/mini/i04 scratch/synth/tag_i04 TAG 0.5
    python3 devtools/recode.py ../dev/mini/i01 scratch/synth/tga_i01 TGA 0.3
    python3 devtools/addsd.py ../dev/mini/i01 scratch/synth/sd_i01 0.8
    python3 devtools/mkitems.py; python3 devtools/mkitems.py div
    python3 devtools/mkitems.py big
    python3 devtools/eval.py data=scratch/synth items=meta_mix,short_mix,short_all,meta_all,big_short,big_meta,frag_i01,frag_i03,gc_i01,gc_i02,gc_i04,tag_i04,tga_i01,tga_i02,short_div,meta_div,sd_i01,sd_i03,sd_gci02
    devtools/sweep.sh "gene_pen=6" "gene_pen=8"  # parameter sweeps
    genecaller/run.sh ../dev/mini/i01/genome.fna out.gff3 8

Parameters can be overridden for experiments as `key=value` arguments after
the thread count (see `Params` in the source); `run.sh` uses the defaults.

## References (ideas only, no code used)

- Hyatt et al. 2010, Prodigal (BMC Bioinformatics 11:119): dynamic
  programming over start/stop nodes, GC frame bias for initial training.
- Lukashin & Borodovsky 1998, GeneMark.hmm; Lomsadze et al. 2018,
  GeneMarkS-2: three-periodic Markov chains, self-training, heuristic models.
- Delcher et al. 1999/2007, Glimmer: interpolated Markov models.
- Borges et al. 2022 and Peters et al. 2022: stop codon recoding in phages,
  detected by comparing gene predictions under alternative codes.
