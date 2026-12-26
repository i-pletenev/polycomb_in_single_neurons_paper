import numpy as np
import pandas as pd
import bioframe as bf

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize, LogNorm, LinearSegmentedColormap
from matplotlib import ticker


CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]


##################################
# Reading ChromHMM output
##################################

def read_segments(path):
    """
    Read ChromHMM *_segments.bed (or any 4-column segmentation, e.g. Roadmap)
    into a dataframe with 'chrom', 'start', 'end', 'state' columns.
    """
    seg = pd.read_table(path, header=None, usecols=[0, 1, 2, 3],
                        names=['chrom', 'start', 'end', 'state'], comment='#')
    seg = seg.loc[seg['chrom'].isin(CHROMS)]
    seg['state'] = seg['state'].astype(str).str.lstrip('E')
    return seg.reset_index(drop=True)


def read_chromhmm_table(path):
    """
    Read emissions / OverlapEnrichment / NeighborhoodEnrichment output.
    Rows are states (int index), the 'Base' row is dropped.
    """
    df = pd.read_table(path, index_col=0)
    df = df.loc[df.index.astype(str).str.isdigit()]
    df.index = df.index.astype(int)
    df.columns = [str(c).split('.bed')[0] for c in df.columns]
    return df.sort_index()


##################################
# State domains vs PcG anchors
##################################

def state_domains(seg, states, merge_gap=2000):
    """
    Segments of selected states merged if separated by <= merge_gap bp.
    states : list of state labels, e.g. ['1'] or ['1', '2']
    """
    sel = seg.loc[seg['state'].isin([str(s) for s in states])]
    dom = bf.merge(sel, min_dist=merge_gap)[['chrom', 'start', 'end']]
    dom['length'] = dom['end'] - dom['start']
    return dom


def length_rule(domains, anchors, min_lengths=(0, 5000, 10000, 15000, 20000)):
    """
    How well state domains longer than a threshold match PcG anchors.
    precision   - fraction of domains overlapping at least one anchor
    sensitivity - fraction of anchors overlapping at least one domain
    """
    anchors = bf.merge(anchors[['chrom', 'start', 'end']], min_dist=0)[['chrom', 'start', 'end']]
    rows = []
    for min_len in min_lengths:
        dom = domains.loc[domains['length'] >= min_len, ['chrom', 'start', 'end']]
        prec = (bf.count_overlaps(dom, anchors)['count'] > 0).mean()
        sens = (bf.count_overlaps(anchors, dom)['count'] > 0).mean()
        rows.append({
            'min_length_kb': min_len // 1000,
            'n_domains': dom.shape[0],
            'Mb': (dom['end'] - dom['start']).sum() / 1e6,
            'precision': prec,
            'sensitivity': sens,
            'F1': 2 * prec * sens / (prec + sens),
        })
    return pd.DataFrame(rows)


def pcg_state(emissions):
    """State with the highest product of Polycomb mark emissions."""
    pcg_marks = [m for m in ['H3K27me3', 'BMI1', 'RING1B'] if m in emissions.columns]
    return emissions[pcg_marks].prod(axis=1).idxmax()


##################################
# Comparison with other segmentations
##################################

def compare_segmentations(ours, ref):
    """
    Base-pair overlap of two genome segmentations.

    Returns
    -------
    frac : pd.DataFrame
        Fraction of each our state (rows) covered by each reference state (columns)
    enrich : pd.DataFrame
        Observed / expected overlap, expected assumes independent segmentations
    """
    ov = bf.overlap(ours, ref, how='inner', suffixes=('', '_ref'))
    ov['bp'] = np.minimum(ov['end'], ov['end_ref']) - np.maximum(ov['start'], ov['start_ref'])
    bp = ov.pivot_table(index='state', columns='state_ref', values='bp', aggfunc='sum', fill_value=0)

    frac = bp.div(bp.sum(axis=1), axis=0)
    expected = np.outer(bp.sum(axis=1), bp.sum(axis=0)) / bp.values.sum()
    enrich = bp / expected
    return frac, enrich


##################################
# Plotting (every heatmap cell is a separate rectangle, so panels stay editable in Illustrator)
##################################

def set_plot_style():
    mpl.rc('svg', fonttype='none')
    mpl.rc('pdf', fonttype=42)
    mpl.rc('font', family='sans-serif', size=7)
    mpl.rc('font', **{'sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans']})
    mpl.rc('axes', linewidth=0.4)
    mpl.rc('xtick.major', width=0.4, size=2)
    mpl.rc('ytick.major', width=0.4, size=2)


def get_cmap(cmap):
    """Matplotlib colormap name or a list of colors."""
    if isinstance(cmap, str):
        return plt.get_cmap(cmap)
    return LinearSegmentedColormap.from_list('custom', cmap)


def heatmap_rects(ax, mat, cmap, norm, x=None, width=1):
    """Draw a matrix as rectangles; row 0 is on top."""
    x = np.arange(mat.shape[1]) * width if x is None else x
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            ax.add_patch(Rectangle((x[j], i), width, 1, facecolor=cmap(norm(mat[i, j])),
                                   edgecolor='none', linewidth=0))
    ax.set_xlim(x[0], x[-1] + width)
    ax.set_ylim(mat.shape[0], 0)


def fold_colorbar(fig, cax, cmap, norm, label):
    """Horizontal colorbar with ticks at 1x, middle and max."""
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation='horizontal')
    vmax = norm.vmax
    if isinstance(norm, LogNorm):
        ticks = [t for t in (1, 10, 100, 1000) if t <= vmax / 2.5] + [vmax]
        cb.ax.minorticks_off()
    else:
        ticks = [1, float(f"{vmax / 2:.1g}"), vmax]
    cb.set_ticks(ticks)
    cb.ax.xaxis.set_major_formatter(ticker.FuncFormatter(lambda v, _: f"{v:.0f}×"))
    cb.set_label(label)
    cb.outline.set_linewidth(0.4)
    return cb


def save_panel(fig, path):
    """Save to svg and pdf without clipping masks (Illustrator turns every clip path into a mask)."""
    for obj in fig.findobj():
        obj.set_clip_on(False)
        obj.set_clip_path(None)
    for ext in ['svg', 'pdf']:
        fig.savefig(f"{path}.{ext}", bbox_inches='tight')
