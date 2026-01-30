\
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Tuple


@dataclass(frozen=True)
class DesignSpec:
    # Desired restriction enzymes (names) for the MCS
    mcs_enzymes: List[str]
    # Requested antibiotic markers (human names, e.g. "Ampicillin")
    antibiotics: List[str]
    # Requested replication markers (ids like "ori_pMB1")
    origins: List[str]
    # Any other lines that don't match known buckets
    other: List[Tuple[str, str]]


def parse_design(path: str | Path) -> List[Tuple[str, str]]:
    """
    Parses a Design.txt file containing:
        Marker_ID, Marker_Value
    Ignores blank lines and comment lines beginning with # or //.
    """
    p = Path(path)
    out: List[Tuple[str, str]] = []
    for raw in p.read_text().splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith("#") or line.startswith("//"):
            continue
        if "," not in line:
            raise ValueError(f"Design line missing comma: {raw}")
        left, right = [x.strip() for x in line.split(",", 1)]
        if not left or not right:
            raise ValueError(f"Invalid design line: {raw}")
        out.append((left, right))
    return out


def bucketize_design(pairs: List[Tuple[str, str]]) -> DesignSpec:
    mcs: List[str] = []
    abx: List[str] = []
    origins: List[str] = []
    other: List[Tuple[str, str]] = []

    for marker_id, value in pairs:
        mid = marker_id.lower()
        if mid.endswith("_site"):
            mcs.append(value)
        elif "antibiotic" in mid or mid.endswith("_gene"):
            abx.append(value)
        elif mid.startswith("ori_") or "replication" in mid or "origin" in mid:
            origins.append(marker_id)
        else:
            other.append((marker_id, value))

    # de-dup while preserving order
    def dedup(xs: List[str]) -> List[str]:
        seen = set()
        out = []
        for x in xs:
            if x not in seen:
                out.append(x)
                seen.add(x)
        return out

    return DesignSpec(
        mcs_enzymes=dedup(mcs),
        antibiotics=dedup(abx),
        origins=dedup(origins),
        other=other,
    )
