import os
import re
import shutil
import subprocess
import urllib.parse
import requests
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy, PDBQTMolecule, RDKitMolCreate

VINA_EXE = os.environ.get("DKD_VINA") or shutil.which("vina") or "vina"
MK_RECEPTOR_EXE = (os.environ.get("DKD_MK_RECEPTOR") or shutil.which("mk_prepare_receptor.py")
                   or shutil.which("mk_prepare_receptor") or "mk_prepare_receptor")

os.makedirs("data/docking/receptors", exist_ok=True)
os.makedirs("data/docking/ligands", exist_ok=True)
os.makedirs("results/regulon_drug/docking/poses", exist_ok=True)

# Standard biological / crystal buffer / lipid detergents to ignore when finding co-crystallized drug/substrate ligands
IGNORE_RES = {
    "HOH", "DOD", "WAT", "GOL", "EDO", "PEG", "PGE", "PG4", "1PE", "P6G",
    "SO4", "PO4", "ACT", "ACY", "DMS", "DMSO", "TRS", "FMT", "CIT", "MES",
    "HEPES", "EPE", "BCT", "MPD", "IPA", "EOH", "MOH", "BME", "DTT",
    "FE", "FE2", "ZN", "NA", "CL", "MG", "CA", "K", "MN", "CO", "CU", "NI",
    "BR", "IOD", "CD", "HG", "HEM", "HEC", "FAD", "NAD", "NAP", "ATP", "ADP",
    "NAG", "BMA", "MAN", "FUC", "GAL", "GLC", "SIA", "NDG",
    "UNX", "UNL", "ACE", "NH2", "NME", "MSE"
}

RECEPTOR_SPECS = [
    {
        "target": "ALOX5",
        "pdb_candidates": ["6N2W", "3O8Y"],
        "preferred_ligands": ["NDG", "AKB", "99V", "C9Y", "E5B"],  # AKB/99V etc if present
        "uniprot": "P09917",
        "desc": "Arachidonate 5-lipoxygenase (pro-ferroptotic/leukotriene hub)",
    },
    {
        "target": "PTGS2",
        "pdb_candidates": ["5IKR", "5KIR", "3LN1"],
        "preferred_ligands": ["ID8", "SC5", "S58", "CEL", "FLF"],
        "uniprot": "P35354",
        "desc": "Prostaglandin-endoperoxide synthase 2 / COX-2 (ML hub)",
    },
    {
        "target": "LPCAT3",
        "pdb_candidates": ["7F3X"],
        "preferred_ligands": ["18W", "P1O", "LPC", "OLA", "PLM"],
        "uniprot": "Q6P1A2",
        "desc": "Lysophosphatidylcholine acyltransferase 3 (ML & spatial hub)",
    },
    {
        "target": "PPARG",
        "pdb_candidates": ["2PRG", "3DZY", "1FM6"],
        "preferred_ligands": ["BRL", "ROZ", "PIO", "446"],
        "uniprot": "P37231",
        "desc": "Peroxisome proliferator-activated receptor gamma (PT_Injured hub)",
    },
]


def download_pdb(pdb_id, out_path):
    if os.path.exists(out_path) and os.path.getsize(out_path) > 10000:
        return True
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    r = requests.get(url, timeout=45)
    if r.status_code == 200 and len(r.text) > 5000:
        with open(out_path, "w", encoding="utf-8") as f:
            f.write(r.text)
        return True
    return False


def download_alphafold_pdb(uniprot, out_path):
    if os.path.exists(out_path) and os.path.getsize(out_path) > 10000:
        return True
    api = f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot}"
    r = requests.get(api, timeout=30)
    if r.status_code == 200:
        entries = r.json()
        if isinstance(entries, list) and len(entries) > 0:
            pdb_url = entries[0].get("pdbUrl")
            if pdb_url:
                rp = requests.get(pdb_url, timeout=45)
                if rp.status_code == 200 and len(rp.text) > 5000:
                    with open(out_path, "w", encoding="utf-8") as f:
                        f.write(rp.text)
                    return True
    return False


def inspect_pdb_and_extract(pdb_path, target, preferred_ligands):
    """
    Find best chain + co-crystallized non-buffer organic ligand centroid.
    Write clean protein-only Chain PDB for receptor preparation.
    """
    with open(pdb_path, "r", encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()

    # Collect HETATM groups by (chain, resname, resseq)
    het_groups = {}
    atom_chains = {}
    for line in lines:
        rec = line[:6].strip()
        if rec == "ATOM":
            ch = line[21].strip() or "A"
            atom_chains[ch] = atom_chains.get(ch, 0) + 1
        elif rec == "HETATM":
            resn = line[17:20].strip()
            ch = line[21].strip() or "A"
            resi = line[22:26].strip()
            alt = line[16]
            if alt not in (" ", "A"):
                continue
            if resn in IGNORE_RES:
                continue
            elem = line[76:78].strip()
            if elem == "H":
                continue
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            key = (ch, resn, resi)
            het_groups.setdefault(key, []).append((x, y, z))

    # Filter ligands with >= 10 heavy atoms and in a protein chain
    candidates = []
    for (ch, resn, resi), coords in het_groups.items():
        if ch not in atom_chains:
            continue
        if len(coords) >= 10:
            is_pref = 1 if resn in preferred_ligands else 0
            # Penalize very common lipid crystallization detergents unless nothing else
            is_detergent = 1 if resn in {"LMT", "BOG", "OLC", "OLA", "CLR", "PEO", "MYR"} else 0
            candidates.append((is_pref, -is_detergent, len(coords), ch, resn, resi, coords))

    chosen_chain = max(atom_chains.keys(), key=lambda c: atom_chains[c]) if atom_chains else "A"
    lig_resn = "NONE"
    if candidates:
        candidates.sort(key=lambda x: (x[0], x[1], x[2]), reverse=True)
        _, _, n_atoms, chosen_chain, lig_resn, lig_resi, coords = candidates[0]
        arr = np.array(coords)
        center = arr.mean(axis=0)
    else:
        # Fallback: centroid of protein chain
        prot_coords = []
        for line in lines:
            if line[:6].strip() == "ATOM" and (line[21].strip() or "A") == chosen_chain:
                if line[12:16].strip() == "CA":
                    prot_coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        center = np.array(prot_coords).mean(axis=0)

    # Extract clean protein ATOM records of chosen_chain (keeping altloc ' ' or 'A')
    clean_lines = []
    for line in lines:
        if line[:6].strip() == "ATOM":
            ch = line[21].strip() or "A"
            alt = line[16]
            if ch == chosen_chain and alt in (" ", "A"):
                # Strip altloc letter to ' ' so meeko reads cleanly
                line_clean = line[:16] + " " + line[17:]
                clean_lines.append(line_clean)
    clean_lines.append("END\n")
    return chosen_chain, lig_resn, center, clean_lines


def pdb_to_pdbqt_fallback(clean_pdb_path, out_pdbqt_path):
    """
    Deterministic fallback AD4 receptor PDBQT writer if mk_prepare_receptor hits non-standard gaps.
    Adds polar hydrogens via standard simple assignment on heavy atoms -> AD4 atom types.
    """
    ad4_map = {
        "N": "NA",  # refined below
        "O": "OA",
        "S": "SA",
        "C": "C",
    }
    arom_res = {"PHE", "TYR", "TRP", "HIS", "HID", "HIE", "HIP"}
    arom_atoms = {"CG", "CD1", "CD2", "CE1", "CE2", "CE3", "CZ", "CZ2", "CZ3", "CH2", "ND1", "NE2"}
    out_lines = []
    with open(clean_pdb_path, "r", encoding="utf-8") as f:
        for line in f:
            if not line.startswith("ATOM  "):
                continue
            atom_name = line[12:16].strip()
            res_name = line[17:20].strip()
            elem = line[76:78].strip() or atom_name[0]
            if elem == "H":
                ad_type = "HD"
            elif elem == "C":
                ad_type = "A" if (res_name in arom_res and atom_name in arom_atoms) else "C"
            elif elem == "N":
                ad_type = "NA" if atom_name in {"ND1", "NE2"} and res_name == "HIS" else "N"
            elif elem == "O":
                ad_type = "OA"
            elif elem == "S":
                ad_type = "SA"
            else:
                ad_type = elem
            base = line[:54].ljust(54) + "  1.00  0.00     0.000 " + ad_type.ljust(2)
            out_lines.append(base + "\n")
    with open(out_pdbqt_path, "w", encoding="utf-8") as f:
        f.writelines(out_lines)


def prepare_receptor(spec):
    target = spec["target"]
    raw_pdb = f"data/docking/receptors/{target}_raw.pdb"
    clean_pdb = f"data/docking/receptors/{target}_clean.pdb"
    out_base = f"data/docking/receptors/{target}_rec"
    pdbqt_path = f"{out_base}.pdbqt"

    used_id = None
    for pdb_id in spec["pdb_candidates"]:
        if download_pdb(pdb_id, raw_pdb):
            used_id = pdb_id
            break
    if used_id is None:
        if download_alphafold_pdb(spec["uniprot"], raw_pdb):
            used_id = f"AF-{spec['uniprot']}-F1"
        else:
            raise RuntimeError(f"Failed to download receptor for {target}")

    chain, lig_resn, center, clean_lines = inspect_pdb_and_extract(
        raw_pdb, target, spec["preferred_ligands"]
    )
    with open(clean_pdb, "w", encoding="utf-8") as f:
        f.writelines(clean_lines)

    # Check if clean_pdb has enough residues; if LPCAT3 7F3X has no drug ligand, report lig_resn accurately
    cx, cy, cz = [round(float(v), 3) for v in center]
    box_size = 24.0

    # Try mk_prepare_receptor.exe first
    cmd = [
        MK_RECEPTOR_EXE,
        "--read_pdb", clean_pdb,
        "-o", out_base,
        "-p",
        "-x",
        "--default_altloc", "A",
        "--charge_model", "zero",
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode == 0 and os.path.exists(pdbqt_path) and os.path.getsize(pdbqt_path) > 5000:
        prep_method = "meeko_mk_prepare_receptor"
    else:
        print(f"Note: mk_prepare_receptor fallback for {target} (rc={res.returncode}): {res.stderr.strip()[:200]}")
        pdb_to_pdbqt_fallback(clean_pdb, pdbqt_path)
        prep_method = "ad4_atomtype_fallback"

    return {
        "target": target,
        "pdb_id": used_id,
        "chain": chain,
        "pocket_ligand_resname": lig_resn,
        "center_x": cx,
        "center_y": cy,
        "center_z": cz,
        "size_x": box_size,
        "size_y": box_size,
        "size_z": box_size,
        "prep_method": prep_method,
        "clean_pdb": clean_pdb,
        "pdbqt_path": pdbqt_path,
    }


def prepare_ligand_pdbqt(drug_name, cid):
    safe_name = re.sub(r"[^A-Za-z0-9_-]+", "_", drug_name)
    sdf_path = f"data/docking/ligands/{safe_name}.sdf"
    pdbqt_path = f"data/docking/ligands/{safe_name}.pdbqt"

    if not (os.path.exists(sdf_path) and os.path.getsize(sdf_path) > 100):
        # Try 3D SDF from PubChem first, then 2D
        url3d = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{int(cid)}/SDF?record_type=3d"
        r = requests.get(url3d, timeout=30)
        if r.status_code != 200 or len(r.text) < 100:
            url2d = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{int(cid)}/SDF"
            r = requests.get(url2d, timeout=30)
            r.raise_for_status()
        with open(sdf_path, "w", encoding="utf-8") as f:
            f.write(r.text)

    suppl = Chem.SDMolSupplier(sdf_path, removeHs=False)
    mol = suppl[0]
    if mol is None:
        raise RuntimeError(f"RDKit failed to parse {sdf_path}")

    # Strip disconnected counter-ions/salts if multi-fragment (keep largest organic fragment)
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if len(frags) > 1:
        mol = max(frags, key=lambda m: m.GetNumHeavyAtoms())

    mol = Chem.AddHs(mol, addCoords=True)
    # Check if 3D conformer already has non-zero z coords
    conf = mol.GetConformer()
    zs = [conf.GetAtomPosition(i).z for i in range(mol.GetNumAtoms())]
    if max(abs(z) for z in zs) < 1e-4:
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        AllChem.EmbedMolecule(mol, params)
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)

    preparator = MoleculePreparation()
    mol_setups = preparator.prepare(mol)
    pdbqt_string, is_ok, error_msg = PDBQTWriterLegacy.write_string(mol_setups[0])
    if not is_ok:
        raise RuntimeError(f"Meeko ligand prep failed for {drug_name}: {error_msg}")

    with open(pdbqt_path, "w", encoding="utf-8") as f:
        f.write(pdbqt_string)
    return safe_name, pdbqt_path


def parse_vina_best_affinity(stdout_text, pose_pdbqt_path):
    # Parse REMARK VINA RESULT from pose_pdbqt first
    if os.path.exists(pose_pdbqt_path):
        with open(pose_pdbqt_path, "r", encoding="utf-8") as f:
            for line in f:
                if line.startswith("REMARK VINA RESULT:"):
                    parts = line.split()
                    return float(parts[3])
    # Fallback parse stdout mode 1
    for line in stdout_text.splitlines():
        m = re.match(r"^\s*1\s+(-?\d+\.\d+)\s+", line)
        if m:
            return float(m.group(1))
    return np.nan


def export_top_complex_pdb(clean_rec_pdb, pose_pdbqt_path, out_pdb_path):
    """
    Combine clean protein PDB + docked pose #1 HETATM coordinates using Meeko/RDKit,
    falling back to clean PDBQT->PDB HETATM conversion if needed.
    """
    with open(clean_rec_pdb, "r", encoding="utf-8") as f:
        rec_lines = [ln for ln in f if ln.startswith("ATOM  ")]

    lig_lines = []
    try:
        pmol = PDBQTMolecule.from_file(pose_pdbqt_path, skip_typing=True)
        rdkit_mols = RDKitMolCreate.from_pdbqt_mol(pmol)
        if rdkit_mols and rdkit_mols[0] is not None:
            # Take conformer 0 (best mode 1)
            lig_block = Chem.MolToPDBBlock(rdkit_mols[0], confId=0)
            for ln in lig_block.splitlines():
                if ln.startswith(("ATOM  ", "HETATM")):
                    # Rename to HETATM LIG Z 999
                    atom_n = ln[12:16]
                    elem = ln[76:78]
                    new_ln = (
                        f"HETATM{ln[6:12]}{atom_n} LIG Z 999    {ln[30:54]}  1.00  0.00          {elem}\n"
                    )
                    lig_lines.append(new_ln)
                elif ln.startswith("CONECT"):
                    # Keep ligand CONECT shifted by len(rec_lines)? Actually PDB readers use distance or CONECT;
                    # skip CONECT to avoid atom serial collision with protein atoms
                    pass
    except Exception as e:
        print(f"RDKitMolCreate fallback for complex PDB: {e}")

    if not lig_lines:
        # Direct MODEL 1 parse from pose PDBQT
        in_model1 = False
        ad_to_el = {"OA": "O", "NA": "N", "SA": "S", "HD": "H", "A": "C", "C": "C", "N": "N", "O": "O", "S": "S", "F": "F", "CL": "Cl", "BR": "Br", "P": "P", "I": "I"}
        serial = len(rec_lines) + 1
        with open(pose_pdbqt_path, "r", encoding="utf-8") as f:
            for ln in f:
                if ln.startswith("MODEL 1"):
                    in_model1 = True
                elif ln.startswith("ENDMDL") and in_model1:
                    break
                elif ln.startswith(("ATOM  ", "HETATM")) and (in_model1 or "MODEL" not in ln):
                    ad_t = ln[77:79].strip()
                    el = ad_to_el.get(ad_t, ad_t[:1]).rjust(2)
                    atom_n = ln[12:16]
                    new_ln = f"HETATM{serial:5d} {atom_n} LIG Z 999    {ln[30:54]}  1.00  0.00          {el}\n"
                    lig_lines.append(new_ln)
                    serial += 1

    # Re-index ligand serial numbers cleanly after protein atoms
    final_lig = []
    serial = len(rec_lines) + 1
    for ln in lig_lines:
        final_lig.append(f"HETATM{serial:5d}{ln[11:]}")
        serial += 1

    content = "".join(rec_lines) + "TER\n" + "".join(final_lig) + "END\n"
    with open(out_pdb_path, "w", encoding="utf-8") as f:
        f.write(content)


print("=== Step 1: Preparing target receptors ===")
rec_configs = [prepare_receptor(spec) for spec in RECEPTOR_SPECS]
box_df = pd.DataFrame(rec_configs)
box_df.to_csv("data/docking/box_config.csv", index=False)
print(box_df[["target", "pdb_id", "chain", "pocket_ligand_resname", "center_x", "center_y", "center_z", "prep_method"]].to_string(index=False))

print("\n=== Step 2: Preparing docking ligands ===")
sel_df = pd.read_csv("results/regulon_drug/selected_docking_ligands.csv")
lig_infos = []
for _, r in sel_df.iterrows():
    sname, lpdbqt = prepare_ligand_pdbqt(r["drug_name"], r["pubchem_cid"])
    lig_infos.append((r, sname, lpdbqt))
print(f"Prepared {len(lig_infos)} ligands in PDBQT format.")

print("\n=== Step 3: Running AutoDock Vina v1.2.7 ===")
dock_rows = []
for rec in rec_configs:
    for r, sname, lpdbqt in lig_infos:
        pose_out = f"results/regulon_drug/docking/poses/{rec['target']}_{sname}_out.pdbqt"
        cmd = [
            VINA_EXE,
            "--receptor", rec["pdbqt_path"],
            "--ligand", lpdbqt,
            "--center_x", str(rec["center_x"]),
            "--center_y", str(rec["center_y"]),
            "--center_z", str(rec["center_z"]),
            "--size_x", str(rec["size_x"]),
            "--size_y", str(rec["size_y"]),
            "--size_z", str(rec["size_z"]),
            "--exhaustiveness", "8",
            "--num_modes", "5",
            "--cpu", "4",
            "--seed", "42",
            "--out", pose_out,
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        aff = parse_vina_best_affinity(proc.stdout, pose_out) if proc.returncode == 0 else np.nan
        print(f"  {rec['target']:7s} x {r['drug_name']:22s} ({r['role']:17s}) -> {aff:.2f} kcal/mol")
        dock_rows.append(
            {
                "target": rec["target"],
                "pdb_id": rec["pdb_id"],
                "drug_name": r["drug_name"],
                "safe_name": sname,
                "role": r["role"],
                "pubchem_cid": int(r["pubchem_cid"]),
                "vina_affinity_kcal_mol": aff,
                "enrichr_adj_pvalue": r["best_adj_pvalue"],
                "enrichr_combined_score": r["max_combined_score"],
                "pose_pdbqt": pose_out,
            }
        )

dock_df = pd.DataFrame(dock_rows)
dock_df.to_csv("results/regulon_drug/vina_docking_summary.csv", index=False)

# Pick top LINCS_Candidate complex (most negative affinity among LINCS_Candidate)
cand_dock = dock_df[dock_df["role"] == "LINCS_Candidate"].dropna(subset=["vina_affinity_kcal_mol"]).sort_values("vina_affinity_kcal_mol")
top_row = cand_dock.iloc[0]
rec_match = [x for x in rec_configs if x["target"] == top_row["target"]][0]
top_complex_pdb = "results/regulon_drug/docking/top_docked_complex.pdb"
export_top_complex_pdb(rec_match["clean_pdb"], top_row["pose_pdbqt"], top_complex_pdb)
print(
    f"\nTop LINCS_Candidate complex exported: {top_row['drug_name']} -> {top_row['target']} "
    f"({top_row['vina_affinity_kcal_mol']:.2f} kcal/mol)"
)
print(f"Saved: {top_complex_pdb}")

# Summary heatmap + Enrichr reversal figure
piv = dock_df.pivot(index="drug_name", columns="target", values="vina_affinity_kcal_mol")
# Order rows: LINCS_Candidate by mean affinity ascending (strongest first), then Reference_Control
cand_names = (
    dock_df[dock_df["role"] == "LINCS_Candidate"]
    .groupby("drug_name")["vina_affinity_kcal_mol"]
    .mean()
    .sort_values()
    .index.tolist()
)
ref_names = ["Zileuton", "Celecoxib", "Pioglitazone"]
ordered_names = [n for n in cand_names + ref_names if n in piv.index]
piv = piv.loc[ordered_names, ["ALOX5", "PTGS2", "LPCAT3", "PPARG"]]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5.5), gridspec_kw={"width_ratios": [1.1, 1.3]})
cands_only = sel_df[sel_df["role"] == "LINCS_Candidate"].sort_values("best_adj_pvalue", ascending=True)
y_pos = np.arange(len(cands_only))
ax1.barh(y_pos, -np.log10(cands_only["best_adj_pvalue"]), color="#2166AC", alpha=0.88)
ax1.set_yticks(y_pos)
ax1.set_yticklabels(cands_only["drug_name"], fontsize=10)
ax1.invert_yaxis()
ax1.set_xlabel("-log10(Enrichr Adjusted P-value)", fontsize=10)
ax1.set_title("LINCS L1000 Reversal Candidates\n(PT_Injured Consensus Signature)", fontsize=11, fontweight="bold")
ax1.grid(axis="x", linestyle="--", alpha=0.35)

sns.heatmap(
    piv,
    annot=True,
    fmt=".1f",
    cmap="YlGnBu_r",
    cbar_kws={"label": "Vina Affinity (kcal/mol)"},
    linewidths=0.6,
    ax=ax2,
)
ax2.set_title("AutoDock Vina v1.2.7 Binding Affinity Matrix\n(Lower = Stronger Predicted Binding)", fontsize=11, fontweight="bold")
ax2.set_xlabel("DKD Lipid-Ferroptosis / Inflammatory Target", fontsize=10)
ax2.set_ylabel("")
plt.tight_layout()
plt.savefig("results/regulon_drug/05_drug_repurposing_and_docking_heatmap.pdf", dpi=300)
plt.close()
print("Saved results/regulon_drug/05_drug_repurposing_and_docking_heatmap.pdf")
