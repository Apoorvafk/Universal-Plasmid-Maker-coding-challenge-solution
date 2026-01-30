\
from __future__ import annotations

from typing import Dict, Iterable, List


# Minimal built-in restriction enzyme recognition sequences (5'->3').
# Add more as needed.
RESTRICTION_SITES: Dict[str, str] = {
    "EcoRI": "GAATTC",
    "BamHI": "GGATCC",
    "HindIII": "AAGCTT",
    "PstI": "CTGCAG",
    "SphI": "GCATGC",
    "SalI": "GTCGAC",
    "XbaI": "TCTAGA",
    "KpnI": "GGTACC",
    "SacI": "GAGCTC",
    "SmaI": "CCCGGG",
    "NotI": "GCGGCCGC",
    # Type IIS enzymes: we treat the recognition motif as the "site" for presence/avoidance
    "BsaI": "GGTCTC",
    "BbsI": "GAAGAC",
    "BsmBI": "CGTCTC",
}


def find_all(seq: str, motif: str, circular: bool = False) -> List[int]:
    """
    Return all start indices where motif occurs in seq.
    If circular=True, also detects wrap-around occurrences.
    """
    seq = seq.upper()
    motif = motif.upper()
    hits: List[int] = []
    n = len(seq)
    m = len(motif)
    if m == 0:
        return hits

    search_seq = seq
    limit = n - m + 1
    if circular:
        search_seq = seq + seq[: m - 1]
        limit = n  # allow starts up to n-1

    i = 0
    while i < limit:
        if search_seq[i : i + m] == motif:
            hits.append(i % n)
            i += 1
        else:
            i += 1
    return sorted(set(hits))


def enzyme_motif(enzyme_name: str) -> str | None:
    return RESTRICTION_SITES.get(enzyme_name)


def enzymes_present(seq: str, enzymes: Iterable[str], circular: bool = False) -> Dict[str, List[int]]:
    present: Dict[str, List[int]] = {}
    for e in enzymes:
        motif = enzyme_motif(e)
        if not motif:
            continue
        hits = find_all(seq, motif, circular=circular)
        if hits:
            present[e] = hits
    return present
