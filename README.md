# -chembl-lipinski-analysis
Physicochemical property analysis and Lipinski's Rule of Five screening of ~1,000 approved drugs from ChEMBL using Python, RDKit, and Pandas.
# @title Default title text
import pandas as pd
import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import Descriptors
from chembl_webresource_client.new_client import new_client

# 1. الاتصال بقاعدة بيانات ChEMBL وسحب 1000 دواء معتمد
molecule = new_client.molecule
res = molecule.filter(max_phase=4, molecule_structures__isnull=False).only(
    ['pref_name', 'molecule_structures']
)[:1000]

# تحويل النتائج إلى جدول
data = []
for item in res:
    name = item.get('pref_name') or "Unknown"
    structs = item.get('molecule_structures')
    smiles = structs.get('canonical_smiles') if structs else None
    if smiles:
        data.append({"Name": name, "SMILES": smiles})

df_drugs = pd.DataFrame(data)
print(f"تم سحب {len(df_drugs)} دواء معتمد من ChEMBL")

# 2. دالة Lipinski لتقييم الجزيئات
def apply_lipinski(df):
    results = []
    for _, row in df.iterrows():
        mol = Chem.MolFromSmiles(row["SMILES"])
        if mol:
            mw = Descriptors.MolWt(mol)
            logp = Descriptors.MolLogP(mol)
            hbd = Descriptors.NumHDonors(mol)
            hba = Descriptors.NumHAcceptors(mol)

            violations = sum([
                mw > 500,
                logp > 5,
                hbd > 5,
                hba > 10
            ])
            is_druglike = "Yes" if violations <= 1 else "No"

            results.append({
                "Name": row["Name"],
                "SMILES": row["SMILES"],
                "MW": round(mw, 2),
                "LogP": round(logp, 2),
                "HBD": hbd,
                "HBA": hba,
                "Violations": violations,
                "Is Drug-like": is_druglike
            })
    return pd.DataFrame(results)

# 3. تشغيل التحليل
df_results = apply_lipinski(df_drugs)

# عرض ملخص سريع للأرقام
print("\n--- ملخص النتائج ---")
print(df_results["Is Drug-like"].value_counts())
display(df_results.head(10))

# 4. رسم بياني (MW vs LogP) لـ 1000 دواء
df_plot = df_results[(df_results["MW"] < 1500) & (df_results["LogP"].between(-10, 15))]

plt.figure(figsize=(9, 6))
colors = df_plot["Is Drug-like"].map({"Yes": "green", "No": "red"})
plt.scatter(df_plot["MW"], df_plot["LogP"], c=colors, alpha=0.5, s=25)

plt.axvline(500, color="black", linestyle="--", label="MW = 500")
plt.axhline(5, color="blue", linestyle="--", label="LogP = 5")

plt.title("Lipinski's Rule of Five: ~1000 Approved Drugs from ChEMBL")
plt.xlabel("Molecular Weight (Da)")
plt.ylabel("LogP")
plt.legend()
plt.grid(True, alpha=0.3)
plt.show()
