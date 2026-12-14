"""Exon-centric coverage view.

Introns are collapsed so every exon is readable; exons run 5'->3' left to
right. Panels, top to bottom:

1. per-base depth, bases below the depth threshold in vermilion;
2. the exon model, numbered and coloured by coverage status
   (only problems are coloured; passing exons stay neutral);
3. optional per-exon log2 ratio against a Pool of Normals, with the
   reference noise band.

Static output (PNG/PDF/SVG) uses matplotlib; HTML output uses Plotly with
hover details. Both share the layout and colour rules below.
"""

from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional, Union

import numpy as np

from exscope.core.exon_coverage import (GeneCoverage, STATUS_FAIL, STATUS_PARTIAL,
                                        STATUS_PASS)

# Okabe-Ito based, colour-blind safe; status is also encoded by hatching/outline
INK = '#1F2933'
MUTED = '#7B8794'
PANEL_BG = '#F5F7FA'
DEPTH = '#2F7F8C'
LOW = '#D55E00'          # vermilion
PARTIAL = '#E69F00'      # orange
GAIN = '#0072B2'         # blue
STATUS_COLOURS = {STATUS_PASS: '#52606D', STATUS_PARTIAL: PARTIAL, STATUS_FAIL: LOW}

LOG2_LINES = [(0.0, INK, '2 copies'), (-1.0, LOW, '1 copy'), (0.585, GAIN, '3 copies')]
LOG2_LOSS, LOG2_GAIN = -0.6, 0.45
LOG2_YMIN, LOG2_YMAX = -2.2, 1.4

STATIC_FORMATS = {'.png', '.pdf', '.svg', '.jpg', '.jpeg'}


@dataclass
class ExonLayout:
    """x positions (arbitrary units) of each exon in display order."""
    x0: np.ndarray
    width: np.ndarray
    gap: float

    @property
    def centre(self) -> np.ndarray:
        return self.x0 + self.width / 2

    @property
    def total(self) -> float:
        return float(self.x0[-1] + self.width[-1])


def compute_layout(gene: GeneCoverage, min_width: float = 12, max_width: float = 60,
                   gap: float = 4) -> ExonLayout:
    """Widths grow with sqrt(length) so long exons don't swamp short ones."""
    lengths = np.array([e.length for e in gene.exons], dtype=float)
    width = np.clip(np.sqrt(lengths) * 1.6, min_width, max_width)
    x0 = np.concatenate([[0.0], np.cumsum(width + gap)[:-1]])
    return ExonLayout(x0=x0, width=width, gap=gap)


def _display_depth(gene: GeneCoverage, exon) -> np.ndarray:
    """Depth in display (5'->3') order."""
    d = exon.depth if exon.depth is not None else np.zeros(exon.length, dtype=np.float32)
    return d[::-1] if gene.strand == '-' else d


def _depth_ymax(gene: GeneCoverage) -> float:
    d = gene.all_depth
    top = float(np.percentile(d, 99.5)) if d.size else 0.0
    return max(top, gene.min_depth * 2.0) * 1.12


def _strand_text(gene: GeneCoverage) -> str:
    if gene.strand == '+':
        return "5′ → 3′  (+ strand)"
    if gene.strand == '-':
        return "5′ → 3′  (− strand, coordinates decreasing)"
    return "genomic order (strand unknown)"


def _titles(gene: GeneCoverage):
    s = gene.summary()
    title = gene.gene
    if gene.transcript is not None:
        kind = 'coding exons' if gene.region_mode == 'cds' and gene.transcript.is_coding else 'exons'
        pad = f" ±{gene.padding} bp" if gene.padding else ''
        subtitle = (f"{s['sample']}  ·  {gene.transcript.describe()}  ·  {s['region']}  ·  "
                    f"{s['n_exons']} {kind}{pad}")
    else:
        subtitle = (f"{s['sample']}  ·  {s['region']}  ·  {s['n_exons']} "
                    f"{gene.label.lower()}s")
    stats = (f"Median {s['median_depth']:,.0f}×  ·  {s['pct_at_min_depth']:.1f}% of bases ≥ "
             f"{gene.min_depth}×  ·  {s['exons_pass']} pass  ·  {s['exons_partial']} partial  ·  "
             f"{s['exons_fail']} fail")
    missing = s.get('exons_not_targeted') or []
    if missing:
        listed = ', '.join(map(str, missing[:6])) + (' …' if len(missing) > 6 else '')
        stats += f"  ·  not in capture design: {gene.label.lower()} {listed}"
    return title, subtitle, stats


def render(gene: GeneCoverage, output: Union[str, Path], dpi: int = 150, **kwargs) -> Path:
    """Render to a file; the format follows the suffix (.html or an image format)."""
    output = Path(output)
    suffix = output.suffix.lower()
    if suffix in ('.html', '.htm'):
        return render_html(gene, output, **kwargs)
    if suffix in STATIC_FORMATS:
        return render_static(gene, output, dpi=dpi)
    raise ValueError(f"Unsupported output format '{suffix}' (use .png, .pdf, .svg or .html)")


# --------------------------------------------------------------------------
# Static (matplotlib)
# --------------------------------------------------------------------------

def render_static(gene: GeneCoverage, output: Union[str, Path], dpi: int = 150) -> Path:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch, Rectangle

    lay = compute_layout(gene)
    n = len(gene.exons)
    thr = gene.min_depth
    statuses = [e.status(thr) for e in gene.exons]
    show_log2 = gene.has_log2

    fig_w = float(np.clip(6 + 0.32 * n, 10, 26))
    ratios = [3.2, 0.95] + ([1.8] if show_log2 else [])
    fig = plt.figure(figsize=(fig_w, sum(ratios) + 1.4), dpi=dpi)
    gs = fig.add_gridspec(len(ratios), 1, height_ratios=ratios, hspace=0.06,
                          top=1 - 1.0 / (sum(ratios) + 1.4), bottom=0.55 / (sum(ratios) + 1.4))
    axes = [fig.add_subplot(gs[i]) for i in range(len(ratios))]
    xlim = (-lay.gap, lay.total + lay.gap)
    for ax in axes:
        ax.set_xlim(*xlim)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
        ax.tick_params(colors=MUTED, labelsize=8)

    # 1. Depth -------------------------------------------------------------
    ax = axes[0]
    ymax = _depth_ymax(gene)
    floor = ymax * 0.015  # zero-depth stretches stay visible
    for i, exon in enumerate(gene.exons):
        d = _display_depth(gene, exon)
        xs = lay.x0[i] + (np.arange(d.size) + 0.5) * (lay.width[i] / max(d.size, 1))
        ax.axvspan(lay.x0[i], lay.x0[i] + lay.width[i], color=PANEL_BG, zorder=0, lw=0)
        ax.fill_between(xs, 0, d, color=DEPTH, lw=0, step='mid', zorder=2)
        low = d < thr
        if low.any():
            ax.fill_between(xs, 0, np.where(low, np.maximum(d, floor), np.nan),
                            color=LOW, lw=0, step='mid', zorder=3)
    ax.axhline(thr, color=LOW, ls=(0, (4, 3)), lw=0.9, zorder=4)
    ax.text(xlim[1], thr, f"{thr}× ", color=LOW, ha='right', va='bottom', fontsize=8)
    ax.set_ylim(0, ymax)
    ax.set_ylabel('Depth (×)', color=INK, fontsize=9)
    ax.set_xticks([])
    ax.spines['bottom'].set_visible(False)
    ax.legend(handles=[Patch(color=DEPTH, label='Per-base depth'),
                       Patch(color=LOW, label=f'Below {thr}×'),
                       Patch(facecolor=STATUS_COLOURS[STATUS_PARTIAL], label=f'{gene.label}: some bases < {thr}×'),
                       Patch(facecolor=STATUS_COLOURS[STATUS_FAIL], hatch='////', edgecolor='white',
                             label=f'{gene.label}: most bases < {thr}×')],
              loc='lower left', bbox_to_anchor=(0, 1.0), ncol=4, frameon=False, fontsize=8,
              handlelength=1.4, columnspacing=1.6)

    # 2. Exon model ------------------------------------------------------------
    ax = axes[1]
    ax.set_ylim(-1, 1)
    ax.axis('off')
    ax.plot([lay.x0[0], lay.total], [0, 0], color=MUTED, lw=1, zorder=1)
    box_pt = lay.width / (xlim[1] - xlim[0]) * fig_w * 72 * 0.88
    crowded = box_pt.min() < 11
    step = max(1, int(np.ceil(n / 25))) if crowded else 1
    for i, exon in enumerate(gene.exons):
        st = statuses[i]
        ax.add_patch(Rectangle((lay.x0[i], -0.42), lay.width[i], 0.84, facecolor=STATUS_COLOURS[st],
                               hatch='////' if st == STATUS_FAIL else None,
                               edgecolor='white' if st == STATUS_FAIL else 'none', lw=0, zorder=2))
        if i < n - 1:
            ax.text(lay.x0[i] + lay.width[i] + lay.gap / 2, 0.62, '//', ha='center',
                    va='center', color=MUTED, fontsize=6)
        label_it = (not crowded) or i % step == 0 or i == n - 1 or st != STATUS_PASS
        if label_it:
            size = float(np.clip(box_pt[i] / (0.62 * len(str(exon.number))), 5.5, 8.5))
            inside = box_pt[i] >= 0.62 * size * len(str(exon.number))
            # Failed boxes are hatched: put the number on a white chip so it stays legible
            chip = (dict(boxstyle='round,pad=0.18', fc='white', ec='none')
                    if inside and st == STATUS_FAIL else None)
            ax.text(lay.centre[i], 0 if inside else 0.68, str(exon.number), ha='center',
                    va='center', fontsize=size, weight='bold', bbox=chip,
                    color=(LOW if chip else 'white') if inside else INK, zorder=3)
    ax.text(lay.total, -0.85, _strand_text(gene), ha='right', va='center', color=MUTED, fontsize=8)

    # 3. log2 ratio --------------------------------------------------------------
    if show_log2:
        ax = axes[2]
        for y, colour, label in LOG2_LINES:
            ax.axhline(y, color=colour, lw=0.8, alpha=0.7,
                       ls='-' if y == 0 else (0, (4, 3)), zorder=1)
            ax.text(xlim[1], y, f" {label}", color=colour, fontsize=7.5, va='center', ha='left')
        for i, exon in enumerate(gene.exons):
            r = exon.log2_ratio
            if r is None or not np.isfinite(r):
                continue
            if exon.log2_spread:
                ax.add_patch(Rectangle((lay.x0[i], -2 * exon.log2_spread), lay.width[i],
                                       4 * exon.log2_spread, color='#DDE3EA', lw=0, zorder=0))
            colour = LOW if r < LOG2_LOSS else (GAIN if r > LOG2_GAIN else INK)
            if r < LOG2_YMIN + 0.1:
                ax.scatter(lay.centre[i], LOG2_YMIN + 0.08, marker='v', s=40, color=LOW, zorder=3)
            else:
                ax.scatter(lay.centre[i], min(r, LOG2_YMAX - 0.05), s=30, color=colour,
                           edgecolor='white', lw=0.6, zorder=3)
        ax.set_ylim(LOG2_YMIN, LOG2_YMAX)
        ax.set_ylabel('log2 ratio\nvs normals', color=INK, fontsize=9)

    # Shared bottom axis: genomic coordinates at a few exon starts
    bottom = axes[-1]
    k = max(1, int(np.ceil(n / 12)))
    idx = list(range(0, n, k))
    bottom.set_xticks(lay.centre[idx])
    bottom.set_xticklabels([f"{gene.exons[i].start + 1:,}" for i in idx], fontsize=7, color=MUTED)
    if not show_log2:
        bottom.axis('on')
        for side in ('left', 'top', 'right'):
            bottom.spines[side].set_visible(False)
        bottom.set_yticks([])
        bottom.spines['bottom'].set_color('#CBD2D9')
    bottom.set_xlabel(f"{gene.chrom} position of {gene.label.lower()} start  ·  introns collapsed, "
                      "widths ∝ √length", color=MUTED, fontsize=8)

    title, subtitle, stats = _titles(gene)
    fig_h = sum(ratios) + 1.4
    top = 1 - 0.18 / fig_h
    t = fig.text(0.012, top, title, fontsize=15, weight='bold', color=INK, va='baseline')
    # Place the subtitle right after the measured title width
    renderer = fig.canvas.get_renderer()
    title_w = t.get_window_extent(renderer=renderer).width / (fig_w * fig.dpi)
    fig.text(0.012 + title_w + 0.008, top, subtitle, fontsize=9.5, color=MUTED, va='baseline')
    fig.text(0.012, top - 0.36 / fig_h, stats, fontsize=9.5, color=INK, va='baseline')

    output = Path(output)
    fig.savefig(output, dpi=dpi, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    return output


# --------------------------------------------------------------------------
# Interactive (Plotly)
# --------------------------------------------------------------------------

def _binned(d: np.ndarray, max_bins: int):
    """(mean, min) per bin so dips survive downsampling."""
    if d.size <= max_bins:
        return d, d
    edges = np.linspace(0, d.size, max_bins + 1).astype(int)
    means = np.add.reduceat(d, edges[:-1]) / np.diff(edges)
    mins = np.minimum.reduceat(d, edges[:-1])
    return means, mins


def render_html(gene: GeneCoverage, output: Union[str, Path], include_plotlyjs='directory',
                max_bins_per_exon: int = 300) -> Path:
    """Interactive version. ``include_plotlyjs='directory'`` writes plotly.min.js
    once next to the HTML (works offline, keeps each page small); use True to
    embed it or 'cdn' to load it from the web."""
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    lay = compute_layout(gene)
    n = len(gene.exons)
    thr = gene.min_depth
    statuses = [e.status(thr) for e in gene.exons]
    show_log2 = gene.has_log2
    rows = 3 if show_log2 else 2
    fig = make_subplots(rows=rows, cols=1, shared_xaxes=True, vertical_spacing=0.03,
                        row_heights=[0.6, 0.15, 0.25][:rows] if show_log2 else [0.78, 0.22])
    ymax = _depth_ymax(gene)
    floor = ymax * 0.015

    low_x, low_y, low_w, low_text = [], [], [], []
    for i, exon in enumerate(gene.exons):
        d = _display_depth(gene, exon)
        mean, mn = _binned(d, max_bins_per_exon)
        bw = lay.width[i] / len(mean)
        xs = lay.x0[i] + (np.arange(len(mean)) + 0.5) * bw
        # genomic position of each bin start (display order respects strand)
        offs = (np.arange(len(mean)) * (d.size / len(mean))).astype(int)
        pos = exon.end - offs if gene.strand == '-' else exon.start + offs + 1
        fig.add_trace(go.Scatter(
            x=np.r_[lay.x0[i], xs, lay.x0[i] + lay.width[i]], y=np.r_[0, mean, 0],
            fill='tozeroy', mode='lines', line=dict(width=0.6, color=DEPTH, shape='hvh'),
            fillcolor=DEPTH, name='Per-base depth', legendgroup='depth', showlegend=(i == 0),
            customdata=np.r_[[pos[0]], pos, [pos[-1]]],
            hovertemplate=(f"{gene.label} {exon.number}<br>{gene.chrom}:%{{customdata:,}}"
                           "<br>Depth %{y:,.0f}×<extra></extra>")), row=1, col=1)
        low = mn < thr
        if low.any():
            low_x.extend(xs[low]); low_y.extend(np.maximum(mn[low], floor)); low_w.extend([bw] * int(low.sum()))
            low_text.extend([f"{gene.label} {exon.number}<br>{gene.chrom}:{p:,}<br>min depth {m:.0f}×"
                             for p, m in zip(pos[low], mn[low])])
        # exon box
        fig.add_shape(type='rect', x0=lay.x0[i], x1=lay.x0[i] + lay.width[i], y0=-0.42, y1=0.42,
                      fillcolor=STATUS_COLOURS[statuses[i]], line=dict(width=0),
                      layer='below', row=2, col=1)
        if statuses[i] == STATUS_FAIL:  # second cue besides colour
            fig.add_shape(type='rect', x0=lay.x0[i], x1=lay.x0[i] + lay.width[i], y0=-0.42, y1=0.42,
                          fillcolor='rgba(0,0,0,0)', line=dict(width=1.5, color=INK, dash='dot'),
                          layer='below', row=2, col=1)
    if low_x:
        fig.add_trace(go.Bar(x=low_x, y=low_y, width=low_w, marker=dict(color=LOW, line=dict(width=0)),
                             name=f'Below {thr}×', hovertext=low_text, hoverinfo='text'), row=1, col=1)
    fig.add_hline(y=thr, line=dict(color=LOW, width=1, dash='dash'), row=1, col=1,
                  annotation_text=f"{thr}×", annotation_position='top right',
                  annotation_font=dict(color=LOW, size=10))

    # exon row: intron line + hover markers carrying the per-exon table
    fig.add_trace(go.Scatter(x=[lay.x0[0], lay.total], y=[0, 0], mode='lines',
                             line=dict(color=MUTED, width=1), hoverinfo='skip', showlegend=False),
                  row=2, col=1)
    table = gene.to_frame()
    pct_col = f'pct_ge_{thr}x'
    hover = [(f"<b>{gene.label} {r[gene.label.lower()]}</b> ({r['status']})<br>"
              + (f"{r['hgvs_region']}<br>" if r.get('hgvs_region') else '')
              + f"{r['chrom']}:{r['start'] + 1:,}-{r['end']:,} · {r['length']} bp<br>"
              f"mean {r['mean_depth']:,.0f}× · min {r['min_depth']:,}×<br>"
              f"{r[pct_col]:.1f}% ≥ {thr}×"
              + (f"<br>below {thr}×: {r.get('low_intervals_hgvs') or r['low_intervals']}"
                 if r['low_intervals'] else '')
              + (f"<br>{r['pct_targeted']:.0f}% inside capture targets"
                 if r.get('pct_targeted') is not None else '')
              + (f"<br>log2 ratio {r['log2_ratio']:+.2f}" if r['log2_ratio'] is not None else ''))
             for _, r in table.iterrows()]
    fig.add_trace(go.Scatter(x=lay.centre, y=np.zeros(n), mode='text',
                             text=[str(e.number) for e in gene.exons],
                             textfont=dict(color='white', size=10), hovertext=hover,
                             hoverinfo='text', showlegend=False), row=2, col=1)

    if show_log2:
        vals = np.array([e.log2_ratio if e.log2_ratio is not None else np.nan for e in gene.exons])
        spread = np.array([2 * e.log2_spread if e.log2_spread else 0 for e in gene.exons])
        colours = [LOW if v < LOG2_LOSS else (GAIN if v > LOG2_GAIN else INK) for v in vals]
        fig.add_trace(go.Scatter(
            x=lay.centre, y=np.clip(vals, LOG2_YMIN + 0.08, LOG2_YMAX), mode='markers',
            marker=dict(color=colours, size=8, line=dict(color='white', width=1)),
            error_y=dict(type='data', array=spread, color='#B8C2CC', thickness=6, width=0),
            name='log2 ratio (± 2·PoN spread)', hovertext=[h for h in hover], hoverinfo='text'),
            row=3, col=1)
        # Reference lines after the trace: Plotly drops add_hline on an empty subplot
        for y, colour, label in LOG2_LINES:
            fig.add_hline(y=y, line=dict(color=colour, width=1, dash='solid' if y == 0 else 'dash'),
                          row=3, col=1, annotation_text=label, annotation_position='right',
                          annotation_font=dict(color=colour, size=10))
        fig.update_yaxes(range=[LOG2_YMIN, LOG2_YMAX], title_text='log2 ratio', row=3, col=1)

    title, subtitle, stats = _titles(gene)
    fig.update_layout(
        template='plotly_white', height=520 + (190 if show_log2 else 0), bargap=0,
        title=dict(text=f"<b>{title}</b>  <span style='font-size:13px;color:{MUTED}'>{subtitle}</span>"
                        f"<br><span style='font-size:13px;color:{INK}'>{stats}</span>", x=0.01),
        legend=dict(orientation='h', yanchor='bottom', y=1.0, x=0),
        margin=dict(l=70, r=90, t=110, b=60), hovermode='closest',
        font=dict(family='Inter, Helvetica, Arial, sans-serif', color=INK),
    )
    fig.update_yaxes(range=[0, ymax], title_text='Depth (×)', row=1, col=1)
    fig.update_yaxes(range=[-1, 1], visible=False, row=2, col=1)
    k = max(1, int(np.ceil(n / 12)))
    idx = list(range(0, n, k))
    for r in range(1, rows + 1):
        fig.update_xaxes(range=[-lay.gap, lay.total + lay.gap], showgrid=False, zeroline=False,
                         showticklabels=(r == rows), row=r, col=1)
    fig.update_xaxes(tickvals=lay.centre[idx], ticktext=[f"{gene.exons[i].start + 1:,}" for i in idx],
                     title_text=f"{gene.chrom} · {_strand_text(gene)} · introns collapsed",
                     row=rows, col=1)
    output = Path(output)
    fig.write_html(str(output), include_plotlyjs=include_plotlyjs, full_html=True)
    return output
