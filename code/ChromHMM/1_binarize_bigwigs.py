#!/usr/bin/env python3

# Binarize BrainTF tracks for DLPFC neurons into ChromHMM input files.
#
# ChIP-seq: mean -log10(Poisson p-value) in 1-kb bins; a bin is "1" if the signal
# is above the knee of the sorted genome-wide signal (separate threshold per mark).
# ATAC-seq: "1" if a bin overlaps an IDR peak.
# Bins from the ENCODE blacklist are set to "2" (missing data).
#
# Usage:
#   python 1_binarize_bigwigs.py --out binarized_core_neuron --blacklist hg38-blacklist.v2.bed.gz

import argparse
import gzip
import os

import numpy as np
import pyBigWig


# BrainTF processed data (PsychENCODE), paths relative to the run directory
BRAINTF = "BrainTF/processed/"
SUFFIX = "_basename_prefix.pooled_x_basename_prefix.pooled.pval.signal.bigwig"

TRACKS = {
    "H3K4me1":  BRAINTF + "H3K4me1_DLPFC-NeuN_Output" + SUFFIX,
    "H3K4me3":  BRAINTF + "H3K4me3_DLPFC-NEUN" + SUFFIX,
    "H3K27ac":  BRAINTF + "H3K27ac_DLPFC-NEUN_Output" + SUFFIX,
    "H3K27me3": BRAINTF + "H3K27me3_DLPFC-NeuN_Output" + SUFFIX,
    "BMI1":     BRAINTF + "BMI1_DLPFC-NeuN_Output" + SUFFIX,
}
ATAC_PEAKS = "BrainTF/ATAC-seq/1238_1242_DLPFC_NeuN_idr.optimal_peak.narrowPeak.gz"

CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
CELL = "Neuron"


def read_bed(path):
    opener = gzip.open if path.endswith(".gz") else open
    ivs = {}
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith(("#", "track", "browser")):
                continue
            chrom, start, end = line.split("\t")[:3]
            ivs.setdefault(chrom, []).append((int(start), int(end)))
    return ivs


def bed_to_bins(ivs, nbins, binsize):
    v = np.zeros(nbins, dtype=np.uint8)
    for start, end in ivs:
        a, b = start // binsize, (end - 1) // binsize
        if a < nbins:
            v[a:min(b, nbins - 1) + 1] = 1
    return v


def knee_threshold(values):
    """Point of the sorted signal curve farthest below the diagonal (both axes scaled to 0-1)."""
    y = np.sort(values)
    if y[-1] <= y[0]:
        return float(y[-1])
    idx = np.linspace(0, len(y) - 1, min(len(y), 200_000)).astype(int)
    ys = y[idx]
    x_norm = np.linspace(0, 1, len(ys))
    y_norm = (ys - ys[0]) / (ys[-1] - ys[0])
    return float(ys[np.argmax(x_norm - y_norm)])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", required=True)
    parser.add_argument("--blacklist")
    parser.add_argument("--binsize", type=int, default=1000)
    args = parser.parse_args()
    bs = args.binsize
    os.makedirs(args.out, exist_ok=True)

    with pyBigWig.open(TRACKS["H3K27me3"]) as bw:
        sizes = bw.chroms()
    nbins = {c: sizes[c] // bs for c in CHROMS if c in sizes}
    chroms = list(nbins)

    # Mean signal per bin
    signal = {}
    for mark, path in TRACKS.items():
        print(mark, flush=True)
        with pyBigWig.open(path) as bw:
            signal[mark] = {}
            for c in chroms:
                vals = bw.stats(c, 0, nbins[c] * bs, type="mean", nBins=nbins[c])
                signal[mark][c] = np.nan_to_num(np.array(vals, dtype=np.float32), nan=0.0)

    # Mark-specific thresholds
    thresholds = {}
    for mark in TRACKS:
        genome = np.concatenate([signal[mark][c] for c in chroms])
        thresholds[mark] = knee_threshold(genome)
        print(f"{mark}\tthreshold {thresholds[mark]:.3f}\t"
              f"{(genome > thresholds[mark]).mean() * 100:.2f}% of bins", flush=True)

    atac = read_bed(ATAC_PEAKS)
    blacklist = read_bed(args.blacklist) if args.blacklist else {}

    # Write one file per chromosome
    marks = list(TRACKS) + ["ATAC"]
    for c in chroms:
        cols = [(signal[m][c] > thresholds[m]).astype(np.uint8) for m in TRACKS]
        cols.append(bed_to_bins(atac.get(c, []), nbins[c], bs))
        mat = np.column_stack(cols)
        if c in blacklist:
            mat[bed_to_bins(blacklist[c], nbins[c], bs).astype(bool), :] = 2

        with open(os.path.join(args.out, f"{CELL}_{c}_binary.txt"), "w") as f:
            f.write(f"{CELL}\t{c}\n" + "\t".join(marks) + "\n")
            np.savetxt(f, mat, fmt="%d", delimiter="\t")

    with open(os.path.join(args.out, "thresholds.tsv"), "w") as f:
        f.write("mark\tthreshold\n")
        for mark, thr in thresholds.items():
            f.write(f"{mark}\t{thr:.4f}\n")


if __name__ == "__main__":
    main()
