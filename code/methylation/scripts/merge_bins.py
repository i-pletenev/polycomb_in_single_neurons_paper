#!/usr/bin/env python3
"""Sums window counts of cell subtypes into EN (Exc-*) and IN (Inh-*) for every stage.

  python3 merge_bins.py hg38.chrom.sizes bins merged

In : bins/allc_PFC-<stage>-<Exc|Inh>-<subtype>.bins100.tsv.gz, written by allc_to_bins.sh
Out: merged/PFC-<stage>-<EN|IN|NEU>.bins100.npz

Counts are additive, so summing the subtypes gives the same numbers as merging the
pseudobulks would. NEU here is simply EN + IN; note that the profiles in the notebook
use a different definition, 0.7 * EN + 0.3 * IN.
Chromosomes that are not in the chrom.sizes file are skipped.
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

cell_types = {'Exc': 'EN', 'Inh': 'IN'}


def load_grid(path, bin_size):
    """Chromosome names, their lengths, and where each chromosome starts in the genome-wide array."""
    chroms, sizes = [], []
    for line in open(path):
        fields = line.split()
        if len(fields) >= 2:
            chroms.append(fields[0])
            sizes.append(int(fields[1]))
    n_bins = np.array([(s + bin_size - 1) // bin_size for s in sizes], dtype=np.int64)
    offsets = np.concatenate([[0], np.cumsum(n_bins)])
    return chroms, np.array(sizes, dtype=np.int64), offsets


def add_file(path, chroms, offsets, bin_size, mc, cov):
    chrom_index = {c: i for i, c in enumerate(chroms)}
    table = pd.read_csv(path, sep='\t', header=None,
                        names=['chrom', 'start', 'end', 'mC', 'cov'],
                        dtype={'chrom': str, 'start': np.int64, 'end': np.int64,
                               'mC': np.int64, 'cov': np.int64})
    ci = table['chrom'].map(chrom_index)
    known = ci.notna().to_numpy()
    index = offsets[ci[known].astype(int).to_numpy()] + table['start'].to_numpy()[known] // bin_size
    mc[index] += table['mC'].to_numpy()[known]      # windows are unique within one file
    cov[index] += table['cov'].to_numpy()[known]
    return int(known.sum()), int((~known).sum())


def save(out_dir, stage, cell_type, bin_size, mc, cov, chroms, sizes, offsets, files):
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, 'PFC-%s-%s.bins%d.npz' % (stage, cell_type, bin_size))
    np.savez_compressed(out, mc=mc, cov=cov, chroms=np.array(chroms), sizes=sizes,
                        off=offsets, bin=bin_size,
                        files=np.array([os.path.basename(f) for f in files]))
    print('%s: %d files, total coverage %.3g' % (out, len(files), cov.sum()))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('chromsizes')
    parser.add_argument('bins_dir')
    parser.add_argument('out_dir')
    parser.add_argument('--bin', type=int, default=100)
    parser.add_argument('--stages', nargs='+', default=['2T', '3T', 'infant', 'adult'])
    args = parser.parse_args()

    chroms, sizes, offsets = load_grid(args.chromsizes, args.bin)
    for stage in args.stages:
        all_mc = np.zeros(offsets[-1], dtype=np.int64)
        all_cov = np.zeros(offsets[-1], dtype=np.int64)
        all_files = []
        for key, cell_type in cell_types.items():
            pattern = 'allc_PFC-%s-%s-*.bins%d.tsv.gz' % (stage, key, args.bin)
            files = sorted(glob.glob(os.path.join(args.bins_dir, pattern)))
            if not files:
                print('no files for %s %s' % (stage, cell_type), file=sys.stderr)
                continue
            mc = np.zeros(offsets[-1], dtype=np.int64)
            cov = np.zeros(offsets[-1], dtype=np.int64)
            for path in files:
                used, skipped = add_file(path, chroms, offsets, args.bin, mc, cov)
                print('  %s: %d windows, %d skipped' % (os.path.basename(path), used, skipped))
            save(args.out_dir, stage, cell_type, args.bin, mc, cov, chroms, sizes, offsets, files)
            all_mc += mc
            all_cov += cov
            all_files += files
        if all_files:
            save(args.out_dir, stage, 'NEU', args.bin, all_mc, all_cov,
                 chroms, sizes, offsets, all_files)


if __name__ == '__main__':
    main()
