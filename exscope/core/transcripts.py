"""Transcript models for clinical exon numbering and HGVS positions.

Capture BEDs and merged gene models number exons in their own order, which
rarely matches the reference transcript used in reports (e.g. MANE Select
NM_007294.4 for BRCA1). This module reads transcripts from a GTF, picks the
reporting transcript, and converts genomic positions to HGVS c./n. notation
so coverage gaps can be reported as "exon 10, c.4097-20_c.4185+20".

Coordinates are 0-based, half-open, like the rest of ExScope.
"""

import gzip
import logging
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple, Union

from exscope.core.contigs import contig_key

_ATTR = re.compile(r'(\S+) "([^"]*)"')
_GENE_KEYS = ('gene_name', 'gene', 'gene_id')
_FEATURES = {'transcript', 'exon', 'CDS', 'start_codon', 'stop_codon'}
MANE_TAGS = {'MANE Select', 'MANE_Select'}
CANONICAL_TAGS = {'Ensembl_canonical', 'RefSeq Select', 'RefSeq_Select'}

REGION_CDS = 'cds'
REGION_EXON = 'exon'


@dataclass
class Transcript:
    """One transcript; ``exons`` hold (number, start, end), 0-based half-open."""
    id: str
    gene: str
    chrom: str
    strand: str
    exons: List[Tuple[int, int, int]] = field(default_factory=list)
    cds_start: Optional[int] = None      # genomic, includes start/stop codons
    cds_end: Optional[int] = None
    tags: Set[str] = field(default_factory=set)
    biotype: str = ''

    # ---- basic properties -------------------------------------------------
    @property
    def is_coding(self) -> bool:
        return self.cds_start is not None and self.cds_end is not None

    @property
    def is_mane(self) -> bool:
        return bool(self.tags & MANE_TAGS)

    @property
    def start(self) -> int:
        return min(s for _, s, _ in self.exons)

    @property
    def end(self) -> int:
        return max(e for _, _, e in self.exons)

    @property
    def length(self) -> int:
        return sum(e - s for _, s, e in self.exons)

    @property
    def cds_length(self) -> int:
        if not self.is_coding:
            return 0
        return sum(max(0, min(e, self.cds_end) - max(s, self.cds_start)) for _, s, e in self.exons)

    @property
    def prefix(self) -> str:
        return 'c.' if self.is_coding else 'n.'

    def describe(self) -> str:
        tag = ' (MANE Select)' if self.is_mane else ''
        return f"{self.id}{tag}"

    # ---- exons in transcription order --------------------------------------
    def ordered_exons(self) -> List[Tuple[int, int, int]]:
        """Exons 5'->3'."""
        return sorted(self.exons, key=lambda x: x[1], reverse=(self.strand == '-'))

    def regions(self, mode: str = REGION_CDS, padding: int = 0) -> List[Tuple[int, int, int]]:
        """Per-exon reporting regions (number, start, end), 5'->3'.

        ``cds`` keeps the coding part of each exon (UTR-only exons are dropped;
        non-coding transcripts fall back to whole exons); ``exon`` keeps whole
        exons. ``padding`` extends each region into the flanking intron, e.g.
        20 bp to cover splice sites. Padded regions never overlap: across a
        short intron the flanks meet in the middle.
        """
        if mode not in (REGION_CDS, REGION_EXON):
            raise ValueError(f"Unknown region mode '{mode}'")
        out = []
        for num, s, e in sorted(self.exons, key=lambda x: x[1]):
            if mode == REGION_CDS and self.is_coding:
                s, e = max(s, self.cds_start), min(e, self.cds_end)
                if s >= e:
                    continue
            out.append([num, max(0, s - padding), e + padding])
        for a, b in zip(out, out[1:]):
            if a[2] > b[1]:
                mid = (a[2] - padding + b[1] + padding) // 2
                a[2], b[1] = mid, mid
        out = [tuple(r) for r in out]
        return out[::-1] if self.strand == '-' else out

    # ---- HGVS --------------------------------------------------------------
    def _index(self):
        """Cache: ordered exons, their 1-based transcript start, CDS tx coords."""
        if getattr(self, '_idx', None) is None:
            ordered = self.ordered_exons()
            tx_starts, t = [], 1
            for _, s, e in ordered:
                tx_starts.append(t)
                t += e - s
            cs = ce = None
            if self.is_coding:
                first = self.cds_start if self.strand == '+' else self.cds_end - 1
                last = self.cds_end - 1 if self.strand == '+' else self.cds_start
                cs, ce = self._tx_coord(first, ordered, tx_starts), self._tx_coord(last, ordered, tx_starts)
            self._idx = (ordered, tx_starts, cs, ce)
        return self._idx

    def _tx_coord(self, g: int, ordered=None, tx_starts=None) -> Optional[int]:
        """1-based transcript coordinate of exonic genomic position ``g``."""
        if ordered is None:
            ordered, tx_starts, _, _ = self._index()
        for (_, s, e), t0 in zip(ordered, tx_starts):
            if s <= g < e:
                return t0 + (g - s if self.strand == '+' else e - 1 - g)
        return None

    def _format_tx(self, t: int) -> str:
        """Transcript coordinate (may be <1 or > length) to c./n. number."""
        _, _, cs, ce = self._index()
        if self.is_coding:
            if t < cs:
                return f"-{cs - t}"
            if t > ce:
                return f"*{t - ce}"
            return str(t - cs + 1)
        if t < 1:
            return f"-{1 - t}"
        if t > self.length:
            return f"*{t - self.length}"
        return str(t)

    def hgvs_position(self, g: int) -> str:
        """HGVS position (without prefix) of 0-based genomic position ``g``."""
        ordered, tx_starts, _, _ = self._index()
        t = self._tx_coord(g, ordered, tx_starts)
        if t is not None:
            return self._format_tx(t)
        plus = self.strand == '+'
        # 5' end and 3' end of the transcript in genomic terms
        five = ordered[0][1] if plus else ordered[0][2] - 1
        three = ordered[-1][2] - 1 if plus else ordered[-1][1]
        if (g < five) if plus else (g > five):          # upstream of the transcript
            return self._format_tx(1 - abs(g - five))
        if (g > three) if plus else (g < three):         # downstream
            return self._format_tx(self.length + abs(g - three))
        # Intronic: between exon i (5') and exon i+1 (3') in transcription order
        for i in range(len(ordered) - 1):
            (_, s1, e1), (_, s2, e2) = ordered[i], ordered[i + 1]
            last5 = e1 - 1 if plus else s1               # last base of the 5' exon
            first3 = s2 if plus else e2 - 1              # first base of the 3' exon
            lo, hi = min(last5, first3), max(last5, first3)
            if lo < g < hi:
                d5, d3 = abs(g - last5), abs(first3 - g)
                if d5 <= d3:   # HGVS: the middle base of an odd-length intron gets '+'
                    return f"{self._format_tx(tx_starts[i] + (e1 - s1) - 1)}+{d5}"
                return f"{self._format_tx(tx_starts[i + 1])}-{d3}"
        raise ValueError(f"Position {g} could not be placed on {self.id}")

    def hgvs_range(self, start: int, end: int) -> str:
        """HGVS range for genomic [start, end), written 5'->3' with prefix."""
        if end - start <= 1:
            return f"{self.prefix}{self.hgvs_position(start)}"
        a, b = (start, end - 1) if self.strand == '+' else (end - 1, start)
        return f"{self.prefix}{self.hgvs_position(a)}_{self.hgvs_position(b)}"


# --------------------------------------------------------------------------
# Reading
# --------------------------------------------------------------------------

def _open(path: Path):
    with open(path, 'rb') as fh:
        magic = fh.read(2)
    return gzip.open(path, 'rt') if magic == b'\x1f\x8b' else open(path, 'r')


class _prefiltered:
    """Iterate GTF lines, letting gzip+grep drop most lines when only a few genes are wanted.

    Python line iteration over a 3M-line GTF takes ~10 s; `grep -F` takes <1 s.
    Falls back to reading in Python when the tools are missing.
    """

    def __init__(self, path: Path, patterns: Optional[List[str]]):
        self.path, self.patterns, self.proc, self.fh = path, patterns, None, None

    def __enter__(self):
        import shutil
        import subprocess
        if self.patterns and shutil.which('grep') and shutil.which('gzip') and shutil.which('cat'):
            with open(self.path, 'rb') as fh:
                gz = fh.read(2) == b'\x1f\x8b'
            args = ['grep', '-F']
            for p in self.patterns:
                args += ['-e', p]
            src = subprocess.Popen(['gzip', '-cd', str(self.path)] if gz else ['cat', str(self.path)],
                                   stdout=subprocess.PIPE)
            self.proc = subprocess.Popen(args, stdin=src.stdout, stdout=subprocess.PIPE, text=True)
            src.stdout.close()
            self._src = src
            self._check_format_python()
            return self.proc.stdout
        self.fh = _open(self.path)
        return self.fh

    def _check_format_python(self):
        with _open(self.path) as fh:
            for line in fh:
                if line.startswith('#'):
                    continue
                cols = line.split('\t')
                if len(cols) >= 9 and '"' not in cols[8] and '=' in cols[8]:
                    raise ValueError(f"{self.path.name} looks like GFF3. Transcript numbering needs "
                                     "a GTF (e.g. the MANE, GENCODE or RefSeq GTF), or convert with "
                                     "`gffread -T`.")
                break

    def __exit__(self, *exc):
        if self.proc is not None:
            self.proc.stdout.close()
            self.proc.wait()
            self._src.wait()
        if self.fh is not None:
            self.fh.close()


def read_transcripts(path: Union[str, Path], genes: Iterable[str]) -> Dict[str, List[Transcript]]:
    """Read transcripts of ``genes`` from a GTF (plain or gzipped) in one pass.

    Genes are matched on gene_name, gene or gene_id, exactly or upper-cased.
    Returns {requested gene: [Transcript, ...]}; genes without hits are absent.
    """
    path = Path(path)
    wanted: Dict[str, str] = {}
    for g in genes:
        wanted[g] = g
        wanted.setdefault(g.upper(), g)
    quoted = [f'"{k}"' for k in wanted]
    few = len(quoted) <= 25

    records: Dict[Tuple[str, str], dict] = {}
    checked_format = False
    with _prefiltered(path, quoted if few else None) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            if not checked_format:
                checked_format = True
                cols = line.split('\t')
                if len(cols) >= 9 and '"' not in cols[8] and '=' in cols[8]:
                    raise ValueError(f"{path.name} looks like GFF3. Transcript numbering needs a GTF "
                                     "(e.g. the MANE, GENCODE or RefSeq GTF), or convert with "
                                     "`gffread -T`.")
            if few and not any(q in line for q in quoted):
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 9 or cols[2] not in _FEATURES:
                continue
            attrs: Dict[str, str] = {}
            tags: Set[str] = set()
            for k, v in _ATTR.findall(cols[8]):
                if k == 'tag':
                    tags.add(v)
                else:
                    attrs.setdefault(k, v)
            gene = next((wanted[attrs[k]] for k in _GENE_KEYS if attrs.get(k) in wanted), None)
            tid = attrs.get('transcript_id')
            if gene is None or not tid:
                continue
            key = (tid, cols[0])
            rec = records.get(key)
            if rec is None:
                rec = records[key] = {'gene': gene, 'chrom': cols[0], 'strand': cols[6],
                                      'exons': [], 'cds': [], 'tags': set(),
                                      'biotype': attrs.get('transcript_biotype',
                                                           attrs.get('transcript_type', ''))}
            rec['tags'] |= tags
            start, end = int(cols[3]) - 1, int(cols[4])
            if cols[2] == 'exon':
                num = attrs.get('exon_number')
                rec['exons'].append((int(num) if num and num.isdigit() else None, start, end))
            elif cols[2] in ('CDS', 'start_codon', 'stop_codon'):
                rec['cds'].append((start, end))

    out: Dict[str, List[Transcript]] = {}
    for (tid, chrom), rec in records.items():
        if not rec['exons']:
            continue
        exons = sorted(set(rec['exons']), key=lambda x: x[1])
        if any(n is None for n, _, _ in exons) or len({n for n, _, _ in exons}) != len(exons):
            order = exons if rec['strand'] != '-' else exons[::-1]
            numbered = {(s, e): i + 1 for i, (_, s, e) in enumerate(order)}
            exons = [(numbered[(s, e)], s, e) for _, s, e in exons]
        tx = Transcript(id=tid, gene=rec['gene'], chrom=chrom, strand=rec['strand'],
                        exons=exons, tags=rec['tags'], biotype=rec['biotype'])
        if rec['cds']:
            tx.cds_start = min(s for s, _ in rec['cds'])
            tx.cds_end = max(e for _, e in rec['cds'])
        out.setdefault(rec['gene'], []).append(tx)
    return out


def _base_id(tid: str) -> str:
    return tid.split('.')[0]


def select_transcript(transcripts: Sequence[Transcript],
                      requested: Optional[Union[str, Iterable[str]]] = None) -> Tuple[Transcript, str]:
    """Choose the reporting transcript. Returns (transcript, reason).

    Order: an explicitly requested ID (version optional) > MANE Select >
    Ensembl canonical / RefSeq Select > longest CDS > longest transcript.
    Transcripts on primary contigs are preferred over alt/fix contigs.
    """
    if not transcripts:
        raise ValueError("No transcripts to choose from")
    if requested:
        ids = [requested] if isinstance(requested, str) else list(requested)
        for want in ids:
            exact = [t for t in transcripts if t.id == want]
            loose = [t for t in transcripts if _base_id(t.id) == _base_id(want)]
            hit = exact or loose
            if hit:
                hit.sort(key=lambda t: '_' in t.chrom)
                return hit[0], 'requested'
        if isinstance(requested, str):
            avail = ', '.join(sorted({t.id for t in transcripts})[:12])
            raise ValueError(f"Transcript {requested} not found for {transcripts[0].gene}. "
                             f"Available: {avail}{' ...' if len(transcripts) > 12 else ''}")

    primary = [t for t in transcripts if '_' not in t.chrom] or list(transcripts)
    mane = [t for t in primary if t.is_mane]
    if mane:
        return mane[0], 'MANE Select'
    canon = [t for t in primary if t.tags & CANONICAL_TAGS]
    if canon:
        return canon[0], 'canonical tag'
    best = max(primary, key=lambda t: (t.cds_length, t.length, -len(t.id)))
    return best, 'longest CDS' if best.is_coding else 'longest transcript'


# --------------------------------------------------------------------------
# Capture targets (design overlay)
# --------------------------------------------------------------------------

def read_targets(bed_path: Union[str, Path],
                 regions: Dict[str, Tuple[str, int, int]]) -> Dict[str, List[Tuple[int, int]]]:
    """Merged target intervals overlapping each region {key: (chrom, start, end)}.

    One streaming pass over the BED, however many regions are asked for.
    """
    by_chrom: Dict[str, List[Tuple[str, int, int]]] = {}
    for key, (c, s, e) in regions.items():
        by_chrom.setdefault(contig_key(c), []).append((key, s, e))
    hits: Dict[str, List[Tuple[int, int]]] = {k: [] for k in regions}
    with _open(Path(bed_path)) as fh:
        for line in fh:
            if line.startswith(('#', 'track', 'browser')):
                continue
            cols = line.split('\t', 3)
            if len(cols) < 3:
                continue
            wanted = by_chrom.get(contig_key(cols[0]))
            if not wanted:
                continue
            try:
                s, e = int(cols[1]), int(cols[2])
            except ValueError:
                continue
            for key, rs, re_ in wanted:
                if s < re_ and e > rs:
                    hits[key].append((s, e))
    merged: Dict[str, List[Tuple[int, int]]] = {}
    for key, ivs in hits.items():
        out: List[List[int]] = []
        for s, e in sorted(ivs):
            if out and s <= out[-1][1]:
                out[-1][1] = max(out[-1][1], e)
            else:
                out.append([s, e])
        merged[key] = [(s, e) for s, e in out]
    return merged


def overlap_fraction(start: int, end: int, intervals: Sequence[Tuple[int, int]]) -> float:
    """Fraction of [start, end) covered by sorted, merged ``intervals``."""
    if end <= start:
        return 0.0
    covered = sum(max(0, min(e, end) - max(s, start)) for s, e in intervals)
    return covered / (end - start)


def is_bed(path: Union[str, Path]) -> bool:
    return Path(path).name.lower().endswith(('.bed', '.bed.gz'))


def is_gtf(path: Union[str, Path]) -> bool:
    name = Path(path).name.lower()
    return name.endswith(('.gtf', '.gtf.gz'))


def transcript_source(annotation: Union[str, Path], transcripts: Optional[Union[str, Path]] = None
                      ) -> Optional[Path]:
    """GTF to take exon numbering from: ``--transcripts`` if given, else a GTF annotation."""
    if transcripts:
        return Path(transcripts)
    return Path(annotation) if is_gtf(annotation) else None
