#!/usr/bin/env python3

# Split merged ChromHMM binary files into mark sets of different models
# and set blacklisted bins to "2" (missing data).
#
#   python select_marks.py bam_binarized/merged --blacklist hg38-blacklist.v2.bed.gz \
#       --model bam_base H3K4me1 H3K4me3 H3K27ac H3K27me3 BMI1 ATAC \
#       --model bam_ring H3K4me1 H3K4me3 H3K27ac H3K27me3 BMI1 RING1B ATAC

import argparse
import glob
import gzip
import os


def blacklist_bins(path, binsize):
    bins = {}
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        for line in f:
            chrom, start, end = line.split("\t")[:3]
            bins.setdefault(chrom, set()).update(range(int(start) // binsize, (int(end) - 1) // binsize + 1))
    return bins


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("merged_dir")
    parser.add_argument("--blacklist", required=True)
    parser.add_argument("--binsize", type=int, default=1000)
    parser.add_argument("--model", nargs="+", action="append", required=True,
                        metavar=("NAME", "MARK"))
    args = parser.parse_args()

    black = blacklist_bins(args.blacklist, args.binsize)

    for path in sorted(glob.glob(os.path.join(args.merged_dir, "*_binary.txt*"))):
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rt") as f:
            cell, chrom = f.readline().split()[:2]
            marks = f.readline().split()
            rows = [line.split() for line in f]
        bl = black.get(chrom, set())

        for name, *keep in args.model:
            idx = [marks.index(m) for m in keep]
            out_dir = f"binarized_{name}"
            os.makedirs(out_dir, exist_ok=True)
            with open(os.path.join(out_dir, f"{cell}_{chrom}_binary.txt"), "w") as o:
                o.write(f"{cell}\t{chrom}\n" + "\t".join(keep) + "\n")
                for i, row in enumerate(rows):
                    vals = ["2"] * len(keep) if i in bl else [row[j] for j in idx]
                    o.write("\t".join(vals) + "\n")


if __name__ == "__main__":
    main()
