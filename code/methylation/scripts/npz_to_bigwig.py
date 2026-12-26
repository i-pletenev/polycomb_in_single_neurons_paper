#!/usr/bin/env python3
"""Makes an mCG bigWig track out of the window counts, for genome browser views. Windows with low coverage are left out of the track instead of being written as zero.

python3 npz_to_bigwig.py /path/to/data/merged/PFC-adult-EN.bins100.npz PFC-adult-EN.mCG.1kb.bw --win 1000
"""
import argparse
import numpy as np
import pyBigWig


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('npz')
    parser.add_argument('out')
    parser.add_argument('--win', type=int, default=1000, help='window size in bp, a multiple of 100')
    parser.add_argument('--mincov-per-kb', type=float, default=20,
                        help='coverage threshold per kb of window')
    parser.add_argument('--no-sex', action='store_true', help='skip chrX, chrY and chrM')
    args = parser.parse_args()

    counts = np.load(args.npz, allow_pickle=False)
    bin_size = int(counts['bin'])
    assert args.win % bin_size == 0, 'the window must be a multiple of %d' % bin_size
    bins_per_window = args.win // bin_size
    mincov = args.mincov_per_kb * args.win / 1000

    chroms = [str(c) for c in counts['chroms']]
    sizes = counts['sizes'].astype(int)
    offsets = counts['off']
    keep = [i for i, c in enumerate(chroms) if not (args.no_sex and c in ['chrX', 'chrY', 'chrM'])]

    bw = pyBigWig.open(args.out, 'w')
    bw.addHeader([(chroms[i], int(sizes[i])) for i in keep])
    for i in keep:
        mc = counts['mc'][offsets[i]:offsets[i + 1]].astype(np.int64)
        cov = counts['cov'][offsets[i]:offsets[i + 1]].astype(np.int64)
        n_windows = -(-len(mc) // bins_per_window)          # the last window can be incomplete
        pad = n_windows * bins_per_window - len(mc)
        window_mc = np.pad(mc, (0, pad)).reshape(n_windows, bins_per_window).sum(1)
        window_cov = np.pad(cov, (0, pad)).reshape(n_windows, bins_per_window).sum(1)

        covered = window_cov >= mincov
        starts = np.arange(n_windows, dtype=np.int64)[covered] * args.win
        ends = np.minimum(starts + args.win, sizes[i])
        values = (window_mc[covered] / window_cov[covered]).astype(np.float64)
        if covered.any():
            bw.addEntries([chroms[i]] * int(covered.sum()), starts.tolist(),
                          ends=ends.tolist(), values=values.tolist())
        print('%s: %d windows, %d written (%.1f%%)'
              % (chroms[i], n_windows, covered.sum(), 100 * covered.mean()))
    bw.close()
    print('done:', args.out)


if __name__ == '__main__':
    main()