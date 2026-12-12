import os
import re
import time
import urllib.parse
import requests
import pandas as pd
import numpy as np

os.makedirs("results/regulon_drug", exist_ok=True)

ENRICHR_BASE = "https://maayanlab.cloud/Enrichr"
PUBCHEM_BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"

with open("results/regulon_drug/cmap_up_150_genes_joint.txt", "r", encoding="utf-8") as f:
    up_genes = [line.strip() for line in f if line.strip()]

with open("results/regulon_drug/cmap_down_150_genes_joint.txt", "r", encoding="utf-8") as f:
    down_genes = [line.strip() for line in f if line.strip()]

print(f"Loaded {len(up_genes)} up genes and {len(down_genes)} down genes.")

# 1. Discover available LINCS / Drug libraries
stats_resp = requests.get(f"{ENRICHR_BASE}/datasetStatistics", timeout=30)
stats_resp.raise_for_status()
all_libs = [s["libraryName"] for s in stats_resp.json().get("statistics", [])]

target_libs_pref = [
    "LINCS_L1000_Chem_Pert_Consensus_Sigs",
    "LINCS_L1000_Chem_Pert_down",
    "LINCS_L1000_Chem_Pert_up",
    "DSigDB",
]
avail_libs = [lib for lib in target_libs_pref if lib in all_libs]
print("Available target Enrichr libraries:", avail_libs)


def submit_list(genes, description):
    payload = {
        "list": (None, "\n".join(genes)),
        "description": (None, description),
    }
    resp = requests.post(f"{ENRICHR_BASE}/addList", files=payload, timeout=30)
    resp.raise_for_status()
    return resp.json()["userListId"]


def query_enrichr(user_list_id, lib_name):
    resp = requests.get(
        f"{ENRICHR_BASE}/enrich",
        params={"userListId": user_list_id, "backgroundType": lib_name},
        timeout=60,
    )
    resp.raise_for_status()
    data = resp.json().get(lib_name, [])
    rows = []
    # Enrichr row format: [rank, term, pvalue, zscore, combined_score, overlapping_genes, adj_pvalue, old_p, old_adj_p]
    for r in data:
        rows.append(
            {
                "library": lib_name,
                "rank": int(r[0]),
                "term": r[1],
                "pvalue": float(r[2]),
                "zscore": float(r[3]),
                "combined_score": float(r[4]),
                "overlap_genes": ";".join(r[5]) if isinstance(r[5], list) else str(r[5]),
                "n_overlap": len(r[5]) if isinstance(r[5], list) else 0,
                "adj_pvalue": float(r[6]),
            }
        )
    return pd.DataFrame(rows)


up_id = submit_list(up_genes, "DKD_PT_Injured_Joint_Up150")
down_id = submit_list(down_genes, "DKD_PT_Injured_Joint_Down150")
print(f"Submitted Enrichr lists: up_id={up_id}, down_id={down_id}")

all_results = []

# Reversal logic:
#   - DKD Up genes reversed by Drug Down signatures (or Consensus "-dn" / "down")
#   - DKD Down genes reversed by Drug Up signatures (or Consensus "-up" / "up")
if "LINCS_L1000_Chem_Pert_Consensus_Sigs" in avail_libs:
    df_c_up_query = query_enrichr(up_id, "LINCS_L1000_Chem_Pert_Consensus_Sigs")
    df_c_up_query["query_set"] = "DKD_Up150"
    df_c_dn_query = query_enrichr(down_id, "LINCS_L1000_Chem_Pert_Consensus_Sigs")
    df_c_dn_query["query_set"] = "DKD_Down150"
    all_results.extend([df_c_up_query, df_c_dn_query])

if "LINCS_L1000_Chem_Pert_down" in avail_libs:
    df_l_dn = query_enrichr(up_id, "LINCS_L1000_Chem_Pert_down")
    df_l_dn["query_set"] = "DKD_Up150"
    all_results.append(df_l_dn)

if "LINCS_L1000_Chem_Pert_up" in avail_libs:
    df_l_up = query_enrichr(down_id, "LINCS_L1000_Chem_Pert_up")
    df_l_up["query_set"] = "DKD_Down150"
    all_results.append(df_l_up)

if "DSigDB" in avail_libs:
    df_dsig_up = query_enrichr(up_id, "DSigDB")
    df_dsig_up["query_set"] = "DKD_Up150"
    all_results.append(df_dsig_up)

raw_df = pd.concat(all_results, ignore_index=True)


def parse_drug_and_dir(row):
    lib = row["library"]
    term = str(row["term"]).strip()
    if lib == "LINCS_L1000_Chem_Pert_Consensus_Sigs":
        # e.g. "sirolimus down" or "vorinostat up" or "BRD-K12345678 down"
        m = re.match(r"^(.*?)[_\s]+(up|dn|down)$", term, flags=re.IGNORECASE)
        if m:
            drug = m.group(1).strip()
            d = m.group(2).lower()
            sig_dir = "down" if d in ("dn", "down") else "up"
        else:
            drug = term
            sig_dir = "unknown"
    elif lib == "LINCS_L1000_Chem_Pert_down":
        # e.g. "LJP006_HCC515_24H-dasatinib-10" or "CPC006_A375_6H:BRD-K...:10"
        sig_dir = "down"
        if "-" in term and ("_" in term.split("-")[0]):
            parts = term.split("-")
            drug = parts[1] if len(parts) >= 2 else term
        elif ":" in term:
            parts = term.split(":")
            drug = parts[1] if len(parts) >= 2 else term
        else:
            drug = term.split(" ")[0]
    elif lib == "LINCS_L1000_Chem_Pert_up":
        sig_dir = "up"
        if "-" in term and ("_" in term.split("-")[0]):
            parts = term.split("-")
            drug = parts[1] if len(parts) >= 2 else term
        elif ":" in term:
            parts = term.split(":")
            drug = parts[1] if len(parts) >= 2 else term
        else:
            drug = term.split(" ")[0]
    else:
        # DSigDB e.g. "arachidonic acid CTD 00005440" or "Zileuton BOSS"
        sig_dir = "target_assoc"
        drug = re.sub(r"\s+(CTD|BOSS|TTD|DrugBank|Kinome|LINCS).*$", "", term, flags=re.IGNORECASE).strip()

    # Check if this row represents a reversal match
    is_reversal = (
        (row["query_set"] == "DKD_Up150" and sig_dir == "down")
        or (row["query_set"] == "DKD_Down150" and sig_dir == "up")
    )
    return pd.Series([drug, sig_dir, is_reversal])


raw_df[["drug_name", "sig_dir", "is_reversal"]] = raw_df.apply(parse_drug_and_dir, axis=1)
raw_df["drug_clean"] = raw_df["drug_name"].str.strip().str.lower()

# Save full raw table filtered to p < 0.05
sig_raw = raw_df[raw_df["pvalue"] < 0.05].copy()
sig_raw.sort_values(["is_reversal", "adj_pvalue", "combined_score"], ascending=[False, True, False], inplace=True)
sig_raw.to_csv("results/regulon_drug/lincs_drug_repurposing_candidates.csv", index=False)
print(f"Saved {len(sig_raw)} significant rows (p<0.05) to results/regulon_drug/lincs_drug_repurposing_candidates.csv")

# Aggregate reversal candidates (especially from Consensus_Sigs and Chem_Pert)
rev_df = sig_raw[sig_raw["is_reversal"]].copy()

# Aggregate by normalized compound name
agg_rows = []
for d_clean, grp in rev_df.groupby("drug_clean"):
    # Display name: prefer non-uppercase consensus name
    disp_names = grp["drug_name"].tolist()
    disp = sorted(disp_names, key=lambda x: (x.startswith("BRD-"), len(x)))[0]
    up_rev = grp[grp["query_set"] == "DKD_Up150"]
    dn_rev = grp[grp["query_set"] == "DKD_Down150"]
    cons_hits = grp[grp["library"] == "LINCS_L1000_Chem_Pert_Consensus_Sigs"]

    best_adj_p = grp["adj_pvalue"].min()
    best_p = grp["pvalue"].min()
    max_comb = grp["combined_score"].max()
    sum_comb = grp["combined_score"].sum()
    has_bidir = (len(up_rev) > 0) and (len(dn_rev) > 0)
    n_libs = grp["library"].nunique()

    # Reversal priority score: bidirectional + consensus + log10(adj_p) + combined_score
    score = (
        (50.0 if has_bidir else 0.0)
        + (20.0 if len(cons_hits) > 0 else 0.0)
        + 5.0 * n_libs
        + min(50.0, -np.log10(max(best_adj_p, 1e-30)))
        + 0.05 * min(max_comb, 500.0)
    )
    overlap_union = ";".join(
        sorted(set(g for s in grp["overlap_genes"].dropna() for g in str(s).split(";") if g))
    )
    agg_rows.append(
        {
            "drug_name": disp,
            "drug_clean": d_clean,
            "bidirectional_reversal": has_bidir,
            "in_consensus_sigs": len(cons_hits) > 0,
            "n_sig_hits": len(grp),
            "best_pvalue": best_p,
            "best_adj_pvalue": best_adj_p,
            "max_combined_score": max_comb,
            "reversal_priority_score": round(score, 3),
            "libraries": ";".join(sorted(grp["library"].unique())),
            "overlap_genes_sample": ";".join(overlap_union.split(";")[:15]),
        }
    )

agg_df = pd.DataFrame(agg_rows).sort_values(
    ["bidirectional_reversal", "in_consensus_sigs", "reversal_priority_score"],
    ascending=[False, False, False],
).reset_index(drop=True)


def check_pubchem_cid(name):
    # Skip uninformative generic BRD codes unless needed, or try resolving them
    q = urllib.parse.quote(name)
    url = f"{PUBCHEM_BASE}/compound/name/{q}/cids/JSON"
    try:
        r = requests.get(url, timeout=15)
        if r.status_code == 200:
            cids = r.json().get("IdentifierList", {}).get("CID", [])
            if cids:
                return int(cids[0])
    except Exception:
        pass
    return None


def is_valid_organic_drug(name, cid):
    if cid is None:
        return False, None
    # Check molecular weight & formula via PubChem properties (avoid inorganic salts/metals or huge polymers)
    url = f"{PUBCHEM_BASE}/compound/cid/{cid}/property/MolecularWeight,CanonicalSMILES,IUPACName/JSON"
    try:
        r = requests.get(url, timeout=15)
        if r.status_code == 200:
            props = r.json()["PropertyTable"]["Properties"][0]
            mw = float(props.get("MolecularWeight", 0))
            if 120 <= mw <= 850:
                return True, mw
    except Exception:
        pass
    return False, None


selected_candidates = []
checked = 0
for _, row in agg_df.iterrows():
    if len(selected_candidates) >= 8:
        break
    dname = str(row["drug_name"])
    # Skip obvious non-small-molecule/vehicle entries or plain BRD codes first unless they map cleanly
    if dname.lower() in {"dmso", "pbs", "water", "ethanol", "vehicle"}:
        continue
    if checked >= 60:
        break
    checked += 1
    cid = check_pubchem_cid(dname)
    ok, mw = is_valid_organic_drug(dname, cid)
    time.sleep(0.2)
    if ok:
        selected_candidates.append(
            {
                "drug_name": dname,
                "role": "LINCS_Candidate",
                "pubchem_cid": cid,
                "molecular_weight": mw,
                "bidirectional_reversal": bool(row["bidirectional_reversal"]),
                "in_consensus_sigs": bool(row["in_consensus_sigs"]),
                "best_pvalue": row["best_pvalue"],
                "best_adj_pvalue": row["best_adj_pvalue"],
                "max_combined_score": row["max_combined_score"],
                "reversal_priority_score": row["reversal_priority_score"],
                "libraries": row["libraries"],
            }
        )

# Add 3 Reference_Control compounds anchored to validated DKD targets (ALOX5, PTGS2, PPARG)
ref_controls = [
    ("Zileuton", "ALOX5 inhibitor (Reference_Control)"),
    ("Celecoxib", "PTGS2 selective inhibitor (Reference_Control)"),
    ("Pioglitazone", "PPARG agonist (Reference_Control)"),
]
for rname, note in ref_controls:
    cid = check_pubchem_cid(rname)
    ok, mw = is_valid_organic_drug(rname, cid)
    # Check if reference drug also appeared in Enrichr raw_df
    sub = raw_df[raw_df["drug_clean"] == rname.lower()]
    bp = sub["pvalue"].min() if len(sub) > 0 else np.nan
    bap = sub["adj_pvalue"].min() if len(sub) > 0 else np.nan
    mc = sub["combined_score"].max() if len(sub) > 0 else np.nan
    selected_candidates.append(
        {
            "drug_name": rname,
            "role": "Reference_Control",
            "pubchem_cid": cid,
            "molecular_weight": mw,
            "bidirectional_reversal": False,
            "in_consensus_sigs": False,
            "best_pvalue": bp,
            "best_adj_pvalue": bap,
            "max_combined_score": mc,
            "reversal_priority_score": np.nan,
            "libraries": note,
        }
    )

sel_df = pd.DataFrame(selected_candidates)
sel_df.to_csv("results/regulon_drug/selected_docking_ligands.csv", index=False)
print("\nSelected docking ligands:")
print(sel_df[["drug_name", "role", "pubchem_cid", "molecular_weight", "best_adj_pvalue", "max_combined_score"]].to_string(index=False))
