\
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

from .design_parser import DesignSpec
from .edit import locate_mcs_window, mutate_to_remove_sites
from .restriction import RESTRICTION_SITES, enzyme_motif, find_all, enzymes_present
from .replication import host_ori_module


@dataclass(frozen=True)
class BuildReport:
    removed_sites: Dict[str, int]
    mcs_window: Tuple[int, int]
    mode: str
    notes: List[str]


def _looks_like_genome(seq: str, threshold: int = 200_000) -> bool:
    return len(seq) >= threshold


def apply_design_to_backbone(
    backbone_seq: str,
    design: DesignSpec,
    *,
    strict: bool = False,
    aggressive: bool = False,
) -> Tuple[str, BuildReport]:
    """
    Edit an existing plasmid backbone so that its MCS restriction sites match design.mcs_enzymes.

    - Enzymes *listed* are allowed/desired.
    - Known enzymes *not listed* are removed from the MCS window (default) or whole sequence (aggressive).

    Returns (new_seq, report).
    """
    seq = backbone_seq.upper()
    notes: List[str] = []

    # Determine desired enzyme set (only those we know motifs for)
    desired = [e for e in design.mcs_enzymes if e in RESTRICTION_SITES]
    unknown_mcs = [e for e in design.mcs_enzymes if e not in RESTRICTION_SITES]
    if unknown_mcs:
        msg = f"Unknown restriction enzyme(s) in design (ignored): {unknown_mcs}"
        if strict:
            raise ValueError(msg)
        notes.append(msg)

    # Find MCS window
    mcs = locate_mcs_window(seq)
    safe_region = None if aggressive else (mcs.start, mcs.end)

    removed: Dict[str, int] = {}
    # Remove all known enzymes not desired (within safe region)
    for enzyme, motif in RESTRICTION_SITES.items():
        if enzyme in desired:
            continue
        hits = find_all(seq, motif, circular=False)
        if not hits:
            continue
        seq2, muts = mutate_to_remove_sites(
            seq,
            target_motif=motif,
            positions=hits,
            disallowed_motifs=[motif],  # only ensure not re-created
            safe_region=safe_region,
        )
        if muts:
            removed[enzyme] = removed.get(enzyme, 0) + muts
            seq = seq2

    # Ensure desired enzymes exist at least once
    present = enzymes_present(seq, desired, circular=False)
    missing = [e for e in desired if e not in present]
    if missing:
        msg = f"Desired enzyme sites missing from backbone: {missing}"
        if strict:
            raise ValueError(msg)
        notes.append(msg + " (not auto-inserted in this safe default build)")

    return seq, BuildReport(removed_sites=removed, mcs_window=(mcs.start, mcs.end), mode="plasmid_edit", notes=notes)


def build_plasmid_from_genome(
    genome_seq: str,
    design: DesignSpec,
    *,
    template_backbone: Optional[str] = None,
    strict: bool = False,
) -> Tuple[str, BuildReport]:
    """
    Construct a plasmid for a host genome by adding a replication origin module
    (predicted from the genome) + then optionally editing a template backbone for MCS.

    If template_backbone is provided, we start from it; otherwise we create a minimal backbone:
        host_ori + synthetic MCS (not implemented here) + (optional markers)
    """
    notes: List[str] = []
    rep = host_ori_module(genome_seq, window=2000)

    if template_backbone is None:
        # Minimal plasmid: ori + MCS as concatenation of desired motifs with spacers
        mcs_parts = []
        for e in design.mcs_enzymes:
            motif = enzyme_motif(e)
            if motif:
                mcs_parts.append(motif)
                mcs_parts.append("GCGG")  # spacer
            else:
                notes.append(f"Unknown enzyme in MCS: {e}")
        plasmid = rep.seq + "TTTT" + "".join(mcs_parts)
        return plasmid, BuildReport(removed_sites={}, mcs_window=(0, 0), mode="genome_build", notes=notes)

    # Start from template, but we do not attempt to splice ori regions; we just prefix the host ori.
    seq = rep.seq + "NNNN" + template_backbone.upper()
    seq, rep2 = apply_design_to_backbone(seq, design, strict=strict, aggressive=False)
    return seq, BuildReport(removed_sites=rep2.removed_sites, mcs_window=rep2.mcs_window, mode="genome_build+template", notes=rep2.notes + notes)


def build(
    input_seq: str,
    design: DesignSpec,
    *,
    mode: str = "auto",
    strict: bool = False,
    aggressive: bool = False,
) -> Tuple[str, BuildReport]:
    """
    Main entry:
    - mode=auto: decide by length threshold
    - mode=plasmid: edit backbone
    - mode=genome: build plasmid using predicted ori
    """
    seq = input_seq.upper()
    if mode not in ("auto", "plasmid", "genome"):
        raise ValueError("mode must be one of: auto, plasmid, genome")

    if mode == "auto":
        mode = "genome" if _looks_like_genome(seq) else "plasmid"

    if mode == "plasmid":
        return apply_design_to_backbone(seq, design, strict=strict, aggressive=aggressive)
    else:
        return build_plasmid_from_genome(seq, design, template_backbone=None, strict=strict)
