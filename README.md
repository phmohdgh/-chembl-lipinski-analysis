# ChEMBL Lipinski Analysis

Analyze up to 1,000 approved drug molecules from ChEMBL using RDKit and
Lipinski's Rule of Five. The script calculates molecular weight (MW), LogP,
hydrogen-bond donors (HBD), hydrogen-bond acceptors (HBA), and the number of
rule violations.

## Requirements

- Python 3.9 or newer
- Internet access to query ChEMBL

Install the dependencies:

```bash
python -m pip install -r requirements.txt
```

## Run

```bash
python analyze_drugs.py
```

By default, the script requests up to 1,000 approved molecules. To change the
maximum:

```bash
python analyze_drugs.py --limit 250
```

The results are saved in the current directory as `lipinski_results.csv` and
`lipinski_analysis.png`. The CSV contains every molecule successfully parsed by
RDKit; the console reports how many records were retrieved and how many SMILES
could be analyzed. ChEMBL may return fewer records than requested.

For this screening, a molecule is marked drug-like when it has no more than one
violation: MW > 500, LogP > 5, HBD > 5, or HBA > 10. This is a simple
rule-of-thumb screen, not a guarantee of drug suitability.
