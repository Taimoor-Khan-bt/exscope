"""Regenerate docs/images/exon_view_example.png from simulated data.

    python docs/make_example_figure.py
"""
from pathlib import Path

import numpy as np

from exscope.core.exon_coverage import Exon, GeneCoverage
from exscope.visualizers import exon_view

rng = np.random.default_rng(7)
lengths = [120, 210, 95, 160, 3400, 180, 140, 230, 110, 190, 150, 260, 130, 175, 300, 205]
exons, pos = [], 100_000
for i, length in enumerate(lengths):
    # amplicon-like depth: piecewise levels with noise
    n_amp = max(1, length // 120)
    levels = rng.uniform(250, 650, n_amp)
    depth = np.repeat(levels, int(np.ceil(length / n_amp)))[:length] * rng.normal(1, 0.04, length)
    if i == 3:                     # dropout at one exon edge
        depth[:35] = rng.uniform(2, 15, 35)
    if i == 11:                    # exon not captured
        depth[:] = rng.uniform(0, 4, length)
    log2 = float(rng.normal(0, 0.07))
    if i in (6, 7, 8):             # simulated heterozygous deletion
        depth *= 0.5
        log2 = float(rng.normal(-1, 0.08))
    exons.append(Exon(i + 1, 'chrS', pos, pos + length, depth=depth.astype(np.float32),
                      log2_ratio=None if i == 11 else log2,
                      log2_spread=float(rng.uniform(0.07, 0.18))))
    pos += length + int(rng.integers(800, 6000))

gene = GeneCoverage('GENE1', 'SIMULATED', 'chrS', '+', exons, min_depth=20)
out = Path(__file__).parent / 'images' / 'exon_view_example.png'
exon_view.render(gene, out, dpi=110)
print(out)
