\
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from .restriction import RESTRICTION_SITES, enzyme_motif, find_all


DNA_ALPHABET = ("A", "C", "G", "T")


@dataclass(frozen=True)
class MCSWindow:
    start: int
    end: int  # exclusive

    def contains(self, idx: int) -> bool:
        return self.start <= idx < self.end

    @property
    def length(self) -> int:
        return self.end - self.start


def locate_mcs_window(seq: str, window: int = 250, step: int = 5) -> MCSWindow:
    """
    Heuristic: MCS tends to be a short region with lots of different restriction sites.
    Scan windows and pick the one with the maximum number of distinct enzyme motifs.
    """
    seq = seq.upper()
    n = len(seq)
    if n <= window:
        return MCSWindow(0, n)

    enzymes = list(RESTRICTION_SITES.keys())
    best = (0, 0, -1)  # (start,end,score)
    for s in range(0, n - window + 1, step):
        chunk = seq[s : s + window]
        score = 0
        for e in enzymes:
            motif = RESTRICTION_SITES[e]
            if motif in chunk:
                score += 1
        if score > best[2]:
            best = (s, s + window, score)
    return MCSWindow(best[0], best[1])


def _creates_disallowed(seq: str, disallowed_motifs: Sequence[str], region_start: int, region_end: int) -> bool:
    """
    Check whether any disallowed motif exists in [region_start, region_end) of seq.
    """
    sub = seq[region_start:region_end]
    for motif in disallowed_motifs:
        if motif in sub:
            return True
    return False


def mutate_to_remove_sites(
    seq: str,
    target_motif: str,
    positions: List[int],
    disallowed_motifs: Sequence[str],
    safe_region: Optional[Tuple[int, int]] = None,
) -> Tuple[str, int]:
    """
    Remove occurrences of target_motif by mutating 1 base per occurrence.
    Only mutates sites whose start is inside safe_region if provided.
    Returns (new_seq, num_mutations).
    """
    seq_list = list(seq.upper())
    n = len(seq_list)
    m = len(target_motif)
    disallowed_motifs = [x.upper() for x in disallowed_motifs]

    def in_safe(pos: int) -> bool:
        if safe_region is None:
            return True
        s, e = safe_region
        return s <= pos < e

    mutations = 0
    for pos in positions:
        if not in_safe(pos):
            continue

        # Verify site still present (may already have been mutated by an earlier change)
        if "".join(seq_list[pos : pos + m]) != target_motif:
            continue

        # Try changing each position in motif; pick first valid substitution
        made = False
        for j in range(m):
            original = seq_list[pos + j]
            for base in DNA_ALPHABET:
                if base == original:
                    continue
                # apply
                seq_list[pos + j] = base
                # local check window: expanded around motif to detect accidental new sites
                local_s = max(0, pos - 12)
                local_e = min(n, pos + m + 12)
                local = "".join(seq_list[local_s:local_e])
                bad = any(mf in local for mf in disallowed_motifs)
                # also ensure we actually broke target
                still = "".join(seq_list[pos : pos + m]) == target_motif
                if (not bad) and (not still):
                    mutations += 1
                    made = True
                    break
                # revert
                seq_list[pos + j] = original
            if made:
                break
        if not made:
            # revert to original in case of partial
            seq_list[pos : pos + m] = list(target_motif)
            raise RuntimeError(f"Could not safely mutate to remove site {target_motif} at {pos}")

    return "".join(seq_list), mutations
