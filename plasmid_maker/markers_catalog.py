\
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Set, Tuple


@dataclass(frozen=True)
class MarkerCatalog:
    """
    Lightweight parser for the provided markers.tab file.

    The provided file is a Markdown table with columns like:
      | Category | Name (short) | ... |
    We treat "Name (short)" as the primary marker key.
    """
    names: Set[str]
    by_category: Dict[str, Set[str]]


def load_markers_tab(path: str | Path) -> MarkerCatalog:
    p = Path(path)
    text = p.read_text()

    names: Set[str] = set()
    by_cat: Dict[str, Set[str]] = {}

    for line in text.splitlines():
        line = line.strip()
        if not line.startswith("|"):
            continue
        # Skip header separator row
        if set(line.replace("|", "").strip()) <= {"-"}:
            continue

        parts = [c.strip() for c in line.strip("|").split("|")]
        if len(parts) < 2:
            continue

        category = parts[0]
        name = parts[1]

        # skip header row
        if category.lower() == "category" or name.lower().startswith("name"):
            continue

        if name:
            names.add(name)
            by_cat.setdefault(category, set()).add(name)

    return MarkerCatalog(names=names, by_category=by_cat)
