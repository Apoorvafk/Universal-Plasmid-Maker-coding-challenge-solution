\
from __future__ import annotations

import argparse
import sys

from .design_parser import bucketize_design, parse_design
from .fasta import read_fasta, write_fasta
from .builder import build
from .markers_catalog import load_markers_tab



def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Universal Plasmid Maker")
    p.add_argument("--input", required=True, help="Input FASTA (genome or plasmid backbone)")
    p.add_argument("--design", required=True, help="Design.txt specifying desired sites/markers")
    p.add_argument("--markers", default=None, help="Optional markers.tab path for validation")
    p.add_argument("--output", required=True, help="Output FASTA path")
    p.add_argument("--mode", default="auto", choices=["auto", "plasmid", "genome"])
    p.add_argument("--strict", action="store_true", help="Fail on unknown markers or unmet requirements")
    p.add_argument("--aggressive", action="store_true", help="Remove disallowed restriction sites across entire sequence")
    args = p.parse_args(argv)

    rec = read_fasta(args.input)
    pairs = parse_design(args.design)
    spec = bucketize_design(pairs)
    # Optional: validate requested marker values against markers.tab
    catalog = None
    if args.markers:
        try:
            catalog = load_markers_tab(args.markers)
        except Exception as e:
            if args.strict:
                raise
            print(f"NOTE: could not parse markers.tab ({args.markers}): {e}", file=sys.stderr)

    if catalog:
        # Validate MCS enzyme names
        unknown_enz = [e for e in spec.mcs_enzymes if e not in catalog.names]
        if unknown_enz:
            msg = f"Design contains enzyme names not present in markers.tab: {unknown_enz}"
            if args.strict:
                raise ValueError(msg)
            print(f"NOTE: {msg}", file=sys.stderr)

    out_seq, report = build(
        rec.seq,
        spec,
        mode=args.mode,
        strict=args.strict,
        aggressive=args.aggressive,
    )

    header = f"{rec.header} | built_by=universal_plasmid_maker | mode={report.mode}"
    write_fasta(args.output, header=header, seq=out_seq)

    # human-readable report to stderr
    print(f"[OK] wrote {args.output}", file=sys.stderr)
    if report.removed_sites:
        print(f"Removed sites: {report.removed_sites}", file=sys.stderr)
    if report.mcs_window != (0, 0):
        print(f"MCS window: {report.mcs_window}", file=sys.stderr)
    for n in report.notes:
        print(f"NOTE: {n}", file=sys.stderr)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
