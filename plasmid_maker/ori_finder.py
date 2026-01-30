\
from __future__ import annotations

from dataclasses import dataclass
from typing import List, Tuple


DnaA_BOXES = [
    "TTATCCACA",  # E. coli consensus
    # Some common variants (very rough)
    "TTATTCACA",
    "TTATCCAAA",
    "TTGTCCACA",
]


@dataclass(frozen=True)
class OriPrediction:
    start: int
    end: int
    score: float
    method: str


def _gc_skew_base(b: str) -> int:
    # G=+1, C=-1, else 0
    if b == "G":
        return 1
    if b == "C":
        return -1
    return 0


def cumulative_gc_skew(seq: str, step: int = 1) -> List[int]:
    """
    Cumulative GC skew series (G - C).
    """
    seq = seq.upper()
    cum = [0]
    s = 0
    for i in range(0, len(seq), step):
        for b in seq[i : i + step]:
            s += _gc_skew_base(b)
        cum.append(s)
    return cum


def predict_ori_region(seq: str, window: int = 2000) -> OriPrediction:
    """
    Heuristic ori predictor for bacterial-like genomes:
    1) Find maximum of cumulative GC-skew (common proxy for ori/ter).
    2) Score a window around that point by DnaA-box enrichment.
    Returns best window.
    """
    seq = seq.upper()
    n = len(seq)
    if n <= window:
        # trivial
        return OriPrediction(0, n, score=0.0, method="trivial")

    cum = cumulative_gc_skew(seq)
    # cum length n+1; indices correspond to bases
    max_idx = max(range(len(cum)), key=lambda i: cum[i])
    center = max_idx  # base index
    # candidate window centered at center (wrap-around allowed)
    half = window // 2
    start = (center - half) % n
    end = (start + window) % n

    # materialize window sequence (circular)
    if start < end:
        win_seq = seq[start:end]
    else:
        win_seq = seq[start:] + seq[:end]

    score = 0.0
    for box in DnaA_BOXES:
        score += win_seq.count(box)

    return OriPrediction(start=start, end=(start + window) % n, score=score, method="gc_skew+dnaa_boxes")
