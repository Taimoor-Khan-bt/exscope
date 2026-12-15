"""Match chromosome names across files that use 'chrX' and files that use 'X'.

Names are translated only where a file is read. Output keeps the names of the
annotation the user supplied, so plots, tables and Pool of Normals joins agree.
"""

from typing import Dict, Iterable, Optional


def contig_key(name: str) -> str:
    """Naming-independent key: 'chrX' and 'X' -> 'X'; 'chrM', 'M' and 'MT' -> 'MT'."""
    key = name[3:] if name[:3].lower() == 'chr' else name
    return 'MT' if key in ('M', 'MT') else key


def resolve_contig(name: str, available: Iterable[str]) -> Optional[str]:
    """The name in ``available`` for contig ``name``, or None.

    An exact match always wins. If several names share the key (a file holding
    both '1' and 'chr1', say), the choice would be a guess, so None is returned.
    """
    available = set(available)
    if name in available:
        return name
    key = contig_key(name)
    hits = [a for a in available if contig_key(a) == key]
    return hits[0] if len(hits) == 1 else None


def contig_map(names: Iterable[str], available: Iterable[str]) -> Dict[str, str]:
    """{name: matching name in ``available``}; names without a match are left out."""
    available = set(available)
    pairs = ((n, resolve_contig(n, available)) for n in set(names))
    return {n: hit for n, hit in pairs if hit is not None}
