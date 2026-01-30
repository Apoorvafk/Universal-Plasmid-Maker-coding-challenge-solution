\
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Tuple


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str


def read_fasta(path: str | Path) -> FastaRecord:
    """Read a single-record FASTA (common for plasmids/genomes in this challenge)."""
    p = Path(path)
    header = None
    seq_parts: list[str] = []
    for line in p.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                raise ValueError("Expected a single FASTA record, got multiple headers.")
            header = line[1:].strip()
        else:
            seq_parts.append(line.upper())
    if header is None:
        raise ValueError(f"No FASTA header found in: {p}")
    seq = "".join(seq_parts)
    # sanity
    allowed = set("ACGTN")
    bad = {c for c in seq if c not in allowed}
    if bad:
        raise ValueError(f"FASTA contains unsupported characters: {sorted(bad)}")
    return FastaRecord(header=header, seq=seq)


def write_fasta(path: str | Path, header: str, seq: str, width: int = 70) -> None:
    p = Path(path)
    seq = seq.upper()
    lines = [f">{header}"]
    for i in range(0, len(seq), width):
        lines.append(seq[i : i + width])
    p.write_text("\n".join(lines) + "\n")
