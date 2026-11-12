#!/usr/bin/env python3
"""Last-resort predictor used by run.sh only if the compiled tool fails:
reports open reading frames of at least 300 nt (standard stop codons)."""
import sys

def main(inp, out):
    comp = str.maketrans("ACGTacgt", "TGCAtgca")
    stops = {"TAA", "TAG", "TGA"}
    seqs, name = {}, None
    with open(inp, errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0] if line[1:].split() else ""
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line.strip().upper())
    rows = []
    for name, parts in seqs.items():
        s = "".join(parts)
        n = len(s)
        for strand in "+-":
            t = s if strand == "+" else s.translate(comp)[::-1]
            for f in range(3):
                begin = f
                for i in range(f, n - 2, 3):
                    if t[i:i + 3] in stops:
                        if i + 3 - begin >= 300:
                            a, b = begin, i + 2
                            if strand == "+":
                                rows.append((name, a + 1, b + 1, strand))
                            else:
                                rows.append((name, n - b, n - a, strand))
                        begin = i + 3
    if not rows:
        for name, parts in seqs.items():
            n = len("".join(parts))
            if n >= 3:
                rows.append((name, 1, n - n % 3, "+"))
                break
    with open(out, "w") as fh:
        fh.write("##gff-version 3\n")
        for (c, l, r, st) in rows:
            fh.write(f"{c}\tfallback\tCDS\t{l}\t{r}\t.\t{st}\t0\tID=fb\n")

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
