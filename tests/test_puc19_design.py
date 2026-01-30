\
from __future__ import annotations

from pathlib import Path

from plasmid_maker.design_parser import bucketize_design, parse_design
from plasmid_maker.fasta import read_fasta
from plasmid_maker.builder import build
from plasmid_maker.restriction import RESTRICTION_SITES


DATA = Path(__file__).parent / "data"


def test_puc19_design_removes_ecori():
    input_fa = DATA / "pUC19.fa"
    design_txt = DATA / "Design_pUC19.txt"

    rec = read_fasta(input_fa)
    spec = bucketize_design(parse_design(design_txt))

    out_seq, report = build(rec.seq, spec, mode="plasmid", strict=True, aggressive=False)

    # EcoRI is not in the design file -> should be removed from the MCS window by default
    assert RESTRICTION_SITES["EcoRI"] not in out_seq

    # The design file requests these enzymes; they should remain present in pUC19
    for e in ["BamHI", "HindIII", "PstI", "SphI", "SalI", "XbaI", "KpnI", "SacI", "SmaI"]:
        assert RESTRICTION_SITES[e] in out_seq, f"{e} site missing"
