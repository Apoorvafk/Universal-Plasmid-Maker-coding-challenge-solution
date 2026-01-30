# Universal Plasmid Maker

A Python-based tool to automatically design a functional plasmid for a given organism by identifying a suitable origin of replication (ORI) and modifying a plasmid backbone according to a user-provided design specification.

This project was built as part of a BIO 434 coding assignment and follows the problem statement closely, including the required pUC19 test case.

---

## Problem Overview

Given:

1. A DNA sequence in FASTA format  
   - Can be a complete genome (unknown organism) or an existing plasmid
2. A Design file specifying:
   - Required restriction enzyme sites (Multiple Cloning Site)
   - Antibiotic resistance markers
   - Replication-related elements

The tool must:

- Identify or select a valid ORI
- Modify the plasmid without disrupting essential genes
- Remove unwanted restriction sites (e.g. EcoRI)
- Output a working plasmid DNA sequence

---

## Test Case Used (As Instructed)

- Input plasmid: `pUC19.fa`
- Design file: `Design_pUC19.txt`

### Key requirement

The design file explicitly removes the EcoRI site.  
Since EcoRI (GAATTC) is present in the original pUC19 sequence, the output plasmid must not contain EcoRI.

This condition is successfully satisfied.

---

## Features Implemented

- FASTA file parsing and writing
- Design file parsing
- Restriction enzyme site detection
- Selective removal of restriction sites using silent point mutations
- Automatic MCS region detection
- Marker lookup using `markers.tab`
- Graceful handling of missing or unknown markers
- Command-line interface (CLI)
- Unit tests using pytest

---

## Biological Assumptions

- A plasmid must contain replication elements to function in a host organism
- Restriction site edits should be limited to the MCS region
- Restriction sites are removed using minimal nucleotide changes
- For genomic inputs, ORI detection can be extended using GC skew and DnaA box motifs (logic scaffold provided)

---

## Project Structure

universal-plasmid-maker/
│
├── plasmid_maker/
│ ├── cli.py # Command-line interface
│ ├── builder.py # Core plasmid construction logic
│ ├── edit.py # Restriction site editing logic
│ ├── io.py # FASTA and file utilities
│
├── tests/
│ ├── data/
│ │ ├── pUC19.fa
│ │ ├── Design_pUC19.txt
│ └── test_puc19_design.py
│
├── markers.tab
├── requirements.txt
└── README.md




---

## How to Run

### 1. Create and activate a virtual environment (Windows)

```bat
python -m venv .venv
.venv\Scripts\activate

pip install -r requirements.txt

python -m plasmid_maker.cli ^
  --input tests\data\pUC19.fa ^
  --design tests\data\Design_pUC19.txt ^
  --output Output.fa

Expected Output 

[OK] wrote Output.fa
Removed sites: {'EcoRI': 1}
MCS window: (40, 290)


Verification

EcoRI (GAATTC) does not exist in Output.fa

Other requested MCS restriction sites remain intact

Essential plasmid components are preserved


Running Tests

pytest -q


All tests pass for the pUC19 design case.
