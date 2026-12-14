"""Shared test fixtures: a small, self-contained BAM + target BED.

The integration tests used to depend on ../ex-data/Example_deduped.bam and
an exome BED outside the repository; on machines without them they silently
"passed". These fixtures generate equivalent data so the tests always run.
"""

import shutil

import numpy as np
import pysam
import pytest

CONTIGS = [('chr13', 60_000), ('chr17', 60_000)]
# Synthetic "genes": (gene, contig, [(start, end), ...]) with known coverage
GENES = {
    'BRCA2': ('chr13', [(10_000, 10_300), (12_000, 12_200), (15_000, 15_400)]),
    'BRCA1': ('chr17', [(20_000, 20_250), (22_000, 22_150)]),
}
READ_LEN = 100
DEPTH = 40  # approximate mean depth over targets

requires_tools = pytest.mark.skipif(
    not (shutil.which('samtools') and shutil.which('mosdepth')),
    reason='samtools and mosdepth are required')


@pytest.fixture(scope='session')
def synthetic_dataset(tmp_path_factory):
    """Return dict(bam=Path, bed=Path, n_mapped=int) for a small indexed BAM."""
    root = tmp_path_factory.mktemp('synthetic')
    rng = np.random.default_rng(42)
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'},
              'SQ': [{'SN': n, 'LN': l} for n, l in CONTIGS]}
    tid = {n: i for i, (n, _) in enumerate(CONTIGS)}

    reads = []
    for gene, (chrom, exons) in GENES.items():
        for start, end in exons:
            n = (end - start + READ_LEN) * DEPTH // READ_LEN
            for pos in rng.integers(start - READ_LEN // 2, end - READ_LEN // 2, n):
                reads.append((tid[chrom], int(pos), 0, 60))
    # Off-target background, one low-MAPQ read, one unmapped-flagged read
    for pos in rng.integers(30_000, 50_000, 200):
        reads.append((tid['chr17'], int(pos), 0, 60))
    reads.append((tid['chr17'], 40_000, 0, 5))
    reads.sort()

    bam = root / 'sample.bam'
    with pysam.AlignmentFile(str(bam), 'wb', header=header) as out:
        for i, (t, pos, flag, mapq) in enumerate(reads):
            a = pysam.AlignedSegment()
            a.query_name = f'read{i}'
            a.query_sequence = 'ACGT' * (READ_LEN // 4)
            a.flag = flag
            a.reference_id = t
            a.reference_start = pos
            a.mapping_quality = mapq
            a.cigarstring = f'{READ_LEN}M'
            a.query_qualities = pysam.qualitystring_to_array('I' * READ_LEN)
            out.write(a)
    pysam.index(str(bam))

    bed = root / 'targets.bed'
    lines = []
    for gene, (chrom, exons) in GENES.items():
        for k, (s, e) in enumerate(exons, 1):
            lines.append((chrom, s, e, f'{gene};NM_{k}'))
    lines.append(('chr17', 55_000, 55_200, 'NOREADS'))
    lines.sort(key=lambda r: (r[0], r[1]))
    bed.write_text(''.join(f'{c}\t{s}\t{e}\t{n}\n' for c, s, e, n in lines))

    return {'bam': bam, 'bed': bed, 'n_mapped': len(reads), 'root': root}
