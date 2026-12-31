import argparse

import matplotlib.pyplot as plt
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors


RESULT_COLUMNS = [
    "Name",
    "SMILES",
    "MW",
    "LogP",
    "HBD",
    "HBA",
    "Violations",
    "Is Drug-like",
]


def parse_args():
    parser = argparse.ArgumentParser(
        description="Analyze approved ChEMBL molecules with Lipinski's Rule of Five."
    )
    parser.add_argument(
        "--limit",
        type=int,
        default=1000,
        help="maximum number of ChEMBL records to request (default: 1000)",
    )
    args = parser.parse_args()
    if args.limit < 1:
        parser.error("--limit must be at least 1")
    return args


def fetch_molecules(limit):
    from chembl_webresource_client.new_client import new_client

    molecule = new_client.molecule
    records = molecule.filter(
        max_phase=4, molecule_structures__isnull=False
    ).only(["pref_name", "molecule_structures"])[:limit]

    molecules = []
    for record in records:
        structures = record.get("molecule_structures")
        smiles = structures.get("canonical_smiles") if structures else None
        if smiles:
            molecules.append(
                {"Name": record.get("pref_name") or "Unknown", "SMILES": smiles}
            )
    return molecules


def analyze_molecules(molecules):
    results = []
    invalid_smiles = 0

    for molecule in molecules:
        mol = Chem.MolFromSmiles(molecule["SMILES"])
        if mol is None:
            invalid_smiles += 1
            continue

        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        hbd = Descriptors.NumHDonors(mol)
        hba = Descriptors.NumHAcceptors(mol)
        violations = sum((mw > 500, logp > 5, hbd > 5, hba > 10))

        results.append(
            {
                "Name": molecule["Name"],
                "SMILES": molecule["SMILES"],
                "MW": round(mw, 2),
                "LogP": round(logp, 2),
                "HBD": hbd,
                "HBA": hba,
                "Violations": violations,
                "Is Drug-like": "Yes" if violations <= 1 else "No",
            }
        )

    return pd.DataFrame(results, columns=RESULT_COLUMNS), invalid_smiles


def save_plot(results):
    plot_data = results[
        (results["MW"] < 1500) & results["LogP"].between(-10, 15)
    ]
    colors = plot_data["Is Drug-like"].map({"Yes": "green", "No": "red"})

    plt.figure(figsize=(9, 6))
    plt.scatter(plot_data["MW"], plot_data["LogP"], c=colors, alpha=0.5, s=25)
    plt.axvline(500, color="black", linestyle="--", label="MW = 500")
    plt.axhline(5, color="blue", linestyle="--", label="LogP = 5")
    plt.title("Lipinski's Rule of Five: Approved Drugs from ChEMBL")
    plt.xlabel("Molecular Weight (Da)")
    plt.ylabel("LogP")
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig("lipinski_analysis.png", dpi=150)
    plt.close()


def main():
    args = parse_args()
    molecules = fetch_molecules(args.limit)
    results, invalid_smiles = analyze_molecules(molecules)
    results.to_csv("lipinski_results.csv", index=False)

    print(f"ChEMBL records with SMILES retrieved: {len(molecules)}")
    print(f"Molecules successfully analyzed: {len(results)}")
    print(f"Invalid SMILES skipped: {invalid_smiles}")
    print("\nLipinski screening summary:")
    if results.empty:
        print("No molecules could be analyzed.")
    else:
        print(results["Is Drug-like"].value_counts().to_string())
        print("\nFirst 10 results:")
        print(results.head(10).to_string(index=False))
        save_plot(results)
        print("\nSaved lipinski_analysis.png")
    print("Saved lipinski_results.csv")


if __name__ == "__main__":
    main()
