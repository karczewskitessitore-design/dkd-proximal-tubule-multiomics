import os
import re
import shutil
import subprocess
import requests
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment

from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy, PDBQTMolecule, RDKitMolCreate

VINA_EXE = os.environ.get("DKD_VINA") or shutil.which("vina") or "vina"
os.makedirs("results/revision", exist_ok=True)
os.makedirs("data/docking/redock", exist_ok=True)

box_df = pd.read_csv("data/docking/box_config.csv")


def get_rcsb_chemcomp_smiles(resname):
    url = f"https://data.rcsb.org/rest/v1/core/chemcomp/{resname}"
    try:
        r = requests.get(url, timeout=20)
        if r.status_code == 200:
            d = r.json()
            desc = d.get("rcsb_chem_comp_descriptor", {})
            return desc.get("smilesstereo") or desc.get("smiles")
    except Exception:
        pass
    return None


def extract_first_native_ligand_pdb(raw_pdb_path, chain, resname):
    lines = []
    target_resi = None
    with open(raw_pdb_path, "r", encoding="utf-8", errors="ignore") as f:
        for ln in f:
            if ln.startswith("HETATM"):
                rn = ln[17:20].strip()
                ch = ln[21].strip() or "A"
                alt = ln[16]
                ri = ln[22:26].strip()
                if rn == resname and ch == chain and alt in (" ", "A"):
                    if target_resi is None:
                        target_resi = ri
                    if ri == target_resi:
                        lines.append(ln[:16] + " " + ln[17:])
    return "".join(lines) + "END\n"


def heavy_atom_coords_from_pdb_block(pdb_block):
    coords = []
    elems = []
    for ln in pdb_block.splitlines():
        if ln.startswith(("ATOM  ", "HETATM")):
            el = ln[76:78].strip() or ln[12:16].strip()[0]
            if el.upper() != "H":
                coords.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
                elems.append(el.upper())
    return np.array(coords), elems


def heavy_atom_coords_from_pdbqt_model1(pdbqt_path):
    coords = []
    in_m1 = False
    with open(pdbqt_path, "r", encoding="utf-8") as f:
        for ln in f:
            if ln.startswith("MODEL 1"):
                in_m1 = True
            elif ln.startswith("ENDMDL") and in_m1:
                break
            elif ln.startswith(("ATOM  ", "HETATM")) and (in_m1 or "MODEL" not in ln):
                ad_t = ln[77:79].strip()
                if ad_t in ("H", "HD"):
                    continue
                coords.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    return np.array(coords)


print("=== [1/3] Native Co-Ligand Re-Docking RMSD Validation ===")
redock_rows = []
for _, row in box_df.iterrows():
    target = row["target"]
    pdb_id = row["pdb_id"]
    chain = str(row["chain"]).strip()
    resn = str(row["pocket_ligand_resname"]).strip()
    raw_pdb = f"data/docking/receptors/{target}_raw.pdb"

    lig_pdb = extract_first_native_ligand_pdb(raw_pdb, chain, resn)
    lig_pdb_path = f"data/docking/redock/{target}_{resn}_native.pdb"
    with open(lig_pdb_path, "w", encoding="utf-8") as f:
        f.write(lig_pdb)

    mol = Chem.MolFromPDBBlock(lig_pdb, removeHs=False, sanitize=True)
    smiles = get_rcsb_chemcomp_smiles(resn)
    if mol is not None and smiles:
        tmpl = Chem.MolFromSmiles(smiles)
        if tmpl is not None:
            try:
                mol = AllChem.AssignBondOrdersFromTemplate(tmpl, mol)
            except Exception as e:
                print(f"  Note {target}/{resn} template assign fallback: {e}")

    mol_h = Chem.AddHs(mol, addCoords=True)
    prep = MoleculePreparation()
    setups = prep.prepare(mol_h)
    pdbqt_str, ok, msg = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        print(f"  Retrying {target}/{resn} with zero charge model (Gasteiger fallback: {str(msg).splitlines()[0]})")
        prep = MoleculePreparation(charge_model="zero")
        setups = prep.prepare(mol_h)
        pdbqt_str, ok, msg = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        raise RuntimeError(f"Native ligand prep failed for {target}/{resn}: {msg}")

    in_pdbqt = f"data/docking/redock/{target}_{resn}_in.pdbqt"
    out_pdbqt = f"data/docking/redock/{target}_{resn}_redock_out.pdbqt"
    with open(in_pdbqt, "w", encoding="utf-8") as f:
        f.write(pdbqt_str)

    cmd = [
        VINA_EXE,
        "--receptor", row["pdbqt_path"],
        "--ligand", in_pdbqt,
        "--center_x", str(row["center_x"]),
        "--center_y", str(row["center_y"]),
        "--center_z", str(row["center_z"]),
        "--size_x", str(row["size_x"]),
        "--size_y", str(row["size_y"]),
        "--size_z", str(row["size_z"]),
        "--exhaustiveness", "8",
        "--num_modes", "5",
        "--cpu", "4",
        "--seed", "42",
        "--out", out_pdbqt,
    ]
    subprocess.run(cmd, check=True, capture_output=True, text=True)

    # Parse Vina score
    best_aff = np.nan
    with open(out_pdbqt, "r", encoding="utf-8") as f:
        for ln in f:
            if ln.startswith("REMARK VINA RESULT:"):
                best_aff = float(ln.split()[3])
                break

    native_coords, _ = heavy_atom_coords_from_pdb_block(lig_pdb)
    docked_coords = heavy_atom_coords_from_pdbqt_model1(out_pdbqt)

    # Symmetry-aware heavy-atom RMSD via optimal Hungarian assignment on pairwise distance matrix
    if len(native_coords) == len(docked_coords):
        dmat = cdist(native_coords, docked_coords)
        r_idx, c_idx = linear_sum_assignment(dmat**2)
        rmsd = float(np.sqrt(np.mean(dmat[r_idx, c_idx] ** 2)))
    else:
        rmsd = np.nan

    print(f"  {target:7s} ({pdb_id}, {resn}): Vina = {best_aff:.3f} kcal/mol | Re-dock Heavy-Atom RMSD = {rmsd:.3f} A (n_heavy={len(native_coords)})")
    redock_rows.append(
        {
            "target": target,
            "pdb_id": pdb_id,
            "native_ligand": resn,
            "n_heavy_atoms": len(native_coords),
            "redock_affinity_kcal_mol": best_aff,
            "redock_heavy_atom_rmsd_A": round(rmsd, 3),
        }
    )

redock_df = pd.DataFrame(redock_rows)
redock_df.to_csv("results/revision/vina_redocking_rmsd.csv", index=False)

print("\n=== [2/3] Computing Ligand Efficiency (LE) & Safety Annotation ===")
vina_df = pd.read_csv("results/regulon_drug/vina_docking_summary.csv")

heavy_counts = {}
for sname in vina_df["safe_name"].unique():
    sdf_p = f"data/docking/ligands/{sname}.sdf"
    sup = Chem.SDMolSupplier(sdf_p, removeHs=True)
    m = sup[0]
    frags = Chem.GetMolFrags(m, asMols=True, sanitizeFrags=True)
    if len(frags) > 1:
        m = max(frags, key=lambda x: x.GetNumHeavyAtoms())
    heavy_counts[sname] = m.GetNumHeavyAtoms()

clinical_map = {
    "Regadenoson": ("FDA_Approved_A2A_Agonist", "High_Prioritized"),
    "Dasatinib": ("FDA_Approved_Senolytic_TKI", "High_Prioritized"),
    "Ibrutinib": ("FDA_Approved_BTK_Inhibitor", "Moderate_Monitor_Renal_Safety"),
    "Lapatinib": ("FDA_Approved_EGFR_ERBB2_Inhibitor", "High_Prioritized"),
    "Clocortolone-Pivalate": ("FDA_Approved_Topical_Corticosteroid", "Moderate_Systemic_Reformulation"),
    "Canertinib": ("Discontinued_Phase2_panErbB_Inhibitor", "Low_Discontinued_Development"),
    "Iobenguane": ("FDA_Approved_Radiopharmaceutical_Oncology", "Excluded_Radiopharmaceutical_Scope"),
    "Carbadox": ("Veterinary_Mutagenic_Feed_Additive", "Excluded_Safety_Hazard"),
    "Zileuton": ("FDA_Approved_ALOX5_Inhibitor", "Reference_Control"),
    "Celecoxib": ("FDA_Approved_PTGS2_Inhibitor", "Reference_Control"),
    "Pioglitazone": ("FDA_Approved_PPARG_Agonist", "Reference_Control"),
}

vina_df["n_heavy_atoms"] = vina_df["safe_name"].map(heavy_counts)
vina_df["ligand_efficiency_kcal_per_ha"] = (-vina_df["vina_affinity_kcal_mol"] / vina_df["n_heavy_atoms"]).round(4)
vina_df["clinical_status"] = vina_df["drug_name"].map(lambda x: clinical_map.get(x, ("Unknown", "Unknown"))[0])
vina_df["translational_priority"] = vina_df["drug_name"].map(lambda x: clinical_map.get(x, ("Unknown", "Unknown"))[1])
vina_df.to_csv("results/revision/vina_docking_with_le_and_safety.csv", index=False)
print(
    vina_df.sort_values("vina_affinity_kcal_mol")
    .head(12)[["target", "drug_name", "role", "vina_affinity_kcal_mol", "n_heavy_atoms", "ligand_efficiency_kcal_per_ha", "translational_priority"]]
    .to_string(index=False)
)

print("\n=== [3/3] Top Complex (Ibrutinib -> LPCAT3) Pocket Contact Residues ===")
top_pdb = "results/regulon_drug/docking/top_docked_complex.pdb"
prot_atoms = []
lig_atoms = []
with open(top_pdb, "r", encoding="utf-8") as f:
    for ln in f:
        if ln.startswith("ATOM  "):
            el = ln[76:78].strip() or ln[12:16].strip()[0]
            if el == "H":
                continue
            prot_atoms.append((
                ln[21].strip() or "A",
                ln[17:20].strip(),
                ln[22:26].strip(),
                ln[12:16].strip(),
                el,
                float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
            ))
        elif ln.startswith("HETATM") and "LIG" in ln:
            el = ln[76:78].strip() or ln[12:16].strip()[0]
            if el == "H":
                continue
            lig_atoms.append((
                ln[12:16].strip(),
                el,
                float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
            ))

p_coords = np.array([[a[5], a[6], a[7]] for a in prot_atoms])
l_coords = np.array([[a[2], a[3], a[4]] for a in lig_atoms])
dists = cdist(p_coords, l_coords)

res_contacts = {}
for i, pa in enumerate(prot_atoms):
    min_d = float(dists[i].min())
    if min_d <= 4.0:
        j = int(dists[i].argmin())
        la = lig_atoms[j]
        is_polar = (pa[4] in ("N", "O") and la[1] in ("N", "O") and min_d <= 3.5)
        key = (pa[0], pa[1], int(pa[2]))
        cur = res_contacts.get(key)
        if cur is None or min_d < cur["min_distance_A"]:
            res_contacts[key] = {
                "chain": pa[0],
                "resname": pa[1],
                "resseq": int(pa[2]),
                "receptor_atom": pa[3],
                "ligand_atom": la[0],
                "min_distance_A": round(min_d, 2),
                "polar_hb_candidate": is_polar,
            }
        elif is_polar:
            cur["polar_hb_candidate"] = True

contact_df = pd.DataFrame(res_contacts.values()).sort_values("min_distance_A")
contact_df.to_csv("results/revision/top_complex_pocket_contacts.csv", index=False)
print(f"Identified {len(contact_df)} pocket residues within 4.0 A of Ibrutinib in LPCAT3 (7F3X):")
print(contact_df.to_string(index=False))
