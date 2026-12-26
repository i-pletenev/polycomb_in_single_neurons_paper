#!/usr/bin/env python3

# Figure 5J-L, Supplementary Tables S6 and S7 and the comparison with Roadmap E073
# from the results of 2_run_chromhmm.sh and 3_run_chromhmm_bam.sh.
#
# Usage:
#   python 4_figures_and_tables.py --run-dir chromhmm_run --out chromhmm_figures

import argparse
import os
import sys

import numpy as np
import pandas as pd
import bioframe as bf
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, LogNorm

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(CODE_DIR, '..', '..', 'data')
sys.path.insert(0, os.path.join(CODE_DIR, 'scripts'))
import chromhmm_utils as cu


N_STATES = 12
PCG_COLOR = '#7B3294'
MARK_ORDER = ['ATAC', 'H3K4me3', 'H3K27ac', 'H3K4me1', 'H3K27me3', 'BMI1']

# OverlapEnrichment column -> label on the plot
OV_COLS = {
    'CGI': 'CGI',
    'CGI_clusters': 'CGI clusters',
    'UMR': 'UMR',
    'PcG_anchors': 'PcG anchors',
}

# Alternative models (Table S7)
MODELS = {
    'Main': 'model_core_neuron_{n}',
    'Reprocessed': 'model_bam_base_{n}',
    '+RING1B': 'model_bam_ring_{n}',
    '+H3K9me3': 'model_bam_k9_{n}',
    '+RING1B+H3K9me3': 'model_bam_ring_k9_{n}',
}


def read_state_names(path):
    """Lines "E1<TAB>TssA"; a header or other lines are skipped."""
    names = {}
    for line in open(path):
        fields = line.rstrip('\r\n').split('\t')
        if len(fields) >= 2 and fields[0].lstrip('E').isdigit():
            names[int(fields[0].lstrip('E'))] = fields[1]
    return names


def plot_emissions(emissions, state_names, pcg_state, out):
    em = emissions[MARK_ORDER].values
    n_states, n_marks = em.shape

    cell = 0.16  # cell size, inches
    left, bottom = 1.1, 0.75
    W, H = left + n_marks * cell + 0.1, bottom + n_states * cell + 0.1
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([left / W, bottom / H, n_marks * cell / W, n_states * cell / H])

    cmap = cu.get_cmap('Blues')
    norm = Normalize(0, 1)
    cu.heatmap_rects(ax, em, cmap, norm)

    # state color chips and names
    for i, state in enumerate(emissions.index):
        is_pcg = state == pcg_state
        ax.add_patch(plt.Rectangle((-6.6, i + 0.1), 0.8, 0.8, facecolor=PCG_COLOR if is_pcg else '#D9D9D9'))
        ax.text(-5.5, i + 0.5, f"{state} {state_names.get(state, '')}", va='center',
                fontweight='bold' if is_pcg else 'normal')
    i = list(emissions.index).index(pcg_state)
    ax.add_patch(plt.Rectangle((0, i), n_marks, 1, facecolor='none', edgecolor=PCG_COLOR, linewidth=1.2))

    ax.set_xticks(np.arange(n_marks) + 0.5, MARK_ORDER, rotation=45, ha='right')
    ax.set_yticks([])
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)

    cax = fig.add_axes([left / W, 0.12 / H, n_marks * cell / W, 0.05 / H])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation='horizontal')
    cb.set_label('Emission probability')
    cb.outline.set_linewidth(0.4)

    cu.save_panel(fig, out)


def plot_neighborhood(nbr, out):
    n_states = nbr.shape[0]
    pos = nbr.columns.astype(float) / 1000  # kb
    step = pos[1] - pos[0]

    fig = plt.figure(figsize=(2.2, 0.9 + n_states * 0.16))
    H = fig.get_figheight()
    ax = fig.add_axes([0.18, 0.4 / H, 0.78, n_states * 0.16 / H])

    cmap = cu.get_cmap('Greys')
    norm = Normalize(0, nbr.values.max())
    cu.heatmap_rects(ax, nbr.values, cmap, norm, x=pos - step / 2, width=step)

    ax.set_yticks(np.arange(n_states) + 0.5, nbr.index)
    ax.set_xlabel('Distance from anchor center, kb')
    ax.set_ylabel('State')

    cax = fig.add_axes([0.18, 1 - 0.3 / H, 0.5, 0.07 / H])
    cu.fold_colorbar(fig, cax, cmap, norm, 'Fold enrichment')
    cax.xaxis.set_label_position('top')
    cax.xaxis.set_ticks_position('top')

    cu.save_panel(fig, out)


def plot_overlap(ov, pcg_state, out):
    n_states, n_cols = ov.shape
    cell = 0.16
    W, H = 0.3 + n_cols * cell + 0.2, 0.2 + n_states * cell + 1.0
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0.3 / W, 1.0 / H, n_cols * cell / W, n_states * cell / H])

    cmap = cu.get_cmap(['#F7F4EF', '#C9B29B', '#7A5C43', '#3E2C20'])
    norm = LogNorm(1, ov.values.max(), clip=True)
    cu.heatmap_rects(ax, ov.values, cmap, norm)

    i = list(ov.index).index(pcg_state)
    ax.add_patch(plt.Rectangle((0, i), n_cols, 1, facecolor='none', edgecolor=PCG_COLOR, linewidth=1.2))
    ax.set_xticks(np.arange(n_cols) + 0.5, [OV_COLS[c] for c in ov.columns], rotation=45, ha='right')
    ax.set_yticks(np.arange(n_states) + 0.5, ov.index)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)

    cax = fig.add_axes([0.3 / W, 0.12 / H, max(n_cols * cell, 0.7) / W, 0.05 / H])
    cu.fold_colorbar(fig, cax, cmap, norm, 'Fold enrichment (log scale)')

    cu.save_panel(fig, out)


def alternative_models(run_dir, anchors):
    rows = []
    for name, model in MODELS.items():
        for n in [12, 15]:
            mdir = os.path.join(run_dir, model.format(n=n))
            if not os.path.exists(os.path.join(mdir, f"emissions_{n}.txt")):
                continue  # e.g. the main model has 12 states only
            em = cu.read_chromhmm_table(os.path.join(mdir, f"emissions_{n}.txt"))
            state = cu.pcg_state(em)
            seg = cu.read_segments(os.path.join(mdir, f"Neuron_{n}_segments.bed"))
            res = cu.length_rule(cu.state_domains(seg, [state]), anchors,
                                 min_lengths=[0, 15000]).set_index('min_length_kb')
            rows.append({
                'model': name, 'states': n, 'pcg_state': state,
                'all_precision': res.loc[0, 'precision'],
                'all_sensitivity': res.loc[0, 'sensitivity'],
                'n_domains_15kb': res.loc[15, 'n_domains'],
                'precision_15kb': res.loc[15, 'precision'],
                'sensitivity_15kb': res.loc[15, 'sensitivity'],
                'F1_15kb': res.loc[15, 'F1'],
            })
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--run-dir', required=True, help='where 2_run_chromhmm.sh and 3_run_chromhmm_bam.sh were run')
    parser.add_argument('--out', default='.')
    parser.add_argument('--anchors', default=os.path.join(DATA_DIR, 'polycomb_dot_anchors.hand_made.bed'))
    parser.add_argument('--names', default=os.path.join(DATA_DIR, 'chromhmm_core_neuron_12.state_names.tsv'))
    args = parser.parse_args()

    os.makedirs(args.out, exist_ok=True)
    out = lambda name: os.path.join(args.out, name)
    model_dir = os.path.join(args.run_dir, f"model_core_neuron_{N_STATES}")
    cu.set_plot_style()
    pd.set_option('display.width', 200)
    pd.set_option('display.max_columns', None)

    seg = cu.read_segments(os.path.join(model_dir, f"Neuron_{N_STATES}_segments.bed"))
    emissions = cu.read_chromhmm_table(os.path.join(model_dir, f"emissions_{N_STATES}.txt"))
    anchors = pd.read_table(args.anchors, header=None, usecols=[0, 1, 2], names=['chrom', 'start', 'end'])

    # State names given by emissions (Roadmap nomenclature)
    state_names = read_state_names(args.names)

    pcg_state = cu.pcg_state(emissions)
    print(f"{anchors.shape[0]} anchors; PcG contact state: {pcg_state}\n")

    # Figure 5J-L
    plot_emissions(emissions, state_names, pcg_state, out(f"Fig5J.emissions_{N_STATES}"))
    nbr = cu.read_chromhmm_table(os.path.join(model_dir, "Neuron_anchors_neighborhood.txt"))
    plot_neighborhood(nbr, out(f"Fig5K.neighborhood_{N_STATES}"))
    ov = cu.read_chromhmm_table(os.path.join(model_dir, "Neuron_overlap.txt"))[list(OV_COLS)]
    plot_overlap(ov, pcg_state, out(f"Fig5L.overlap_{N_STATES}"))
    print("Overlap enrichment (Figure 5L):\n", ov.round(1), "\n")

    # Comparison with Roadmap DLPFC (E073)
    e073 = cu.read_segments(os.path.join(args.run_dir, "E073_15_coreMarks_hg38lift_mnemonics.bed.gz"))
    frac, enrich = cu.compare_segmentations(seg, e073)
    best = pd.DataFrame({
        'best_by_fraction': frac.idxmax(axis=1),
        'fraction': frac.max(axis=1).round(2),
        'best_by_enrichment': enrich.idxmax(axis=1),
        'enrichment': enrich.max(axis=1).round(1),
    })
    best.index = best.index.astype(int)
    best = best.sort_index()
    best.to_csv(out("E073_comparison.tsv"), sep='\t')
    print("Best E073 match for each state:\n", best, "\n")

    # Fraction of the genome and of anchors in each state
    # (an anchor is counted for every state it overlaps, so anchors_% does not sum up to 100)
    seg['length'] = seg['end'] - seg['start']
    hit = bf.overlap(anchors, seg, how='inner', suffixes=('', '_seg'))\
        .drop_duplicates(['chrom', 'start', 'end', 'state_seg'])
    state_cov = pd.DataFrame({
        'genome_%': seg.groupby('state')['length'].sum() / seg['length'].sum() * 100,
        'anchors_%': hit.groupby('state_seg').size() / anchors.shape[0] * 100,
    }).fillna(0)
    state_cov.index = state_cov.index.astype(int)
    state_cov = state_cov.sort_index().round(1)
    state_cov.to_csv(out("state_coverage.tsv"), sep='\t')
    print("Genome and anchor coverage:\n", state_cov, "\n")

    # Table S6: PcG contact domains (segments <=2 kb apart merged) of different length
    pcg_dom = cu.state_domains(seg, [pcg_state], merge_gap=2000)
    table_s6 = cu.length_rule(pcg_dom, anchors, min_lengths=[0, 5000, 10000, 15000, 20000])
    table_s6.to_csv(out("TableS6.pcg_color_domains.tsv"), sep='\t', index=False)
    print("Table S6:\n", table_s6.round(2), "\n")

    # domains >=15 kb (best F1) are the final PcG contact color
    pcg_dom.loc[pcg_dom['length'] >= 15000, ['chrom', 'start', 'end']]\
        .to_csv(out("PcG_contact_color.domains_15kb.bed"), sep='\t', index=False, header=False)

    # Table S7
    table_s7 = alternative_models(args.run_dir, anchors)
    table_s7.to_csv(out("TableS7.chromhmm_models.tsv"), sep='\t', index=False)
    print("Table S7:\n", table_s7.round(2))


if __name__ == '__main__':
    main()
