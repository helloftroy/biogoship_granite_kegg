#!/usr/bin/env python3
"""R99 helper (runs on Morrill): write the first N read pairs of a paired fastq, optionally truncating each pair to
lengths drawn from a joint (length 1, length 2) distribution (a pair is only ever shortened, never padded).

  python scripts/truncate_pairs.py R1 R2 OUT1 OUT2 N [--lengths LENGTHS.tsv] [--seed 0]

LENGTHS.tsv: columns len1, len2, count (cluster/harmonize_reads.sbatch --lengths). Reads/writes through pigz (gzip if absent).
Prints: pairs written, mean read length before and after.
"""

import argparse
import shutil
import subprocess

import numpy as np


GZ = "pigz" if shutil.which("pigz") else "gzip"


def reader(path):
    p = subprocess.Popen([GZ, "-dc", path], stdout=subprocess.PIPE, bufsize=1 << 20)
    return p, p.stdout


def writer(path):
    f = open(path, "wb")
    p = subprocess.Popen([GZ, "-1"] + (["-p", "4"] if GZ == "pigz" else []), stdin=subprocess.PIPE, stdout=f, bufsize=1 << 20)
    return p, f


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("r1")
    ap.add_argument("r2")
    ap.add_argument("out1")
    ap.add_argument("out2")
    ap.add_argument("n", type=int)
    ap.add_argument("--lengths")
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    if a.lengths:
        t = np.loadtxt(a.lengths, delimiter="\t", skiprows=1)
        L1, L2, w = t[:, 0].astype(int), t[:, 1].astype(int), t[:, 2] / t[:, 2].sum()
        draw = rng.choice(len(w), size=a.n, p=w)
        cut1, cut2 = L1[draw], L2[draw]
    p1, i1 = reader(a.r1)
    p2, i2 = reader(a.r2)
    w1, f1 = writer(a.out1)
    w2, f2 = writer(a.out2)
    n, before, after = 0, 0, 0
    while n < a.n:
        rec1 = [i1.readline() for _ in range(4)]
        rec2 = [i2.readline() for _ in range(4)]
        if not rec1[0] or not rec2[0]:
            break
        for rec, out, cut in ((rec1, w1.stdin, cut1[n] if a.lengths else None), (rec2, w2.stdin, cut2[n] if a.lengths else None)):
            seq, qual = rec[1].rstrip(b"\n"), rec[3].rstrip(b"\n")
            before += len(seq)
            if cut is not None and cut < len(seq):
                seq, qual = seq[:cut], qual[:cut]
            after += len(seq)
            out.write(rec[0] + seq + b"\n" + rec[2] + qual + b"\n")
        n += 1
    for p in (p1, p2):
        p.kill()
    for w, f in ((w1, f1), (w2, f2)):
        w.stdin.close()
        w.wait()
        f.close()
    print(f"pairs {n}; mean read length {before / max(2 * n, 1):.1f} -> {after / max(2 * n, 1):.1f}")
    if n < a.n:
        print(f"WARNING: input had only {n} pairs (asked {a.n})")


if __name__ == "__main__":
    main()
