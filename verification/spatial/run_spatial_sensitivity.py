"""Run from the project root. Requires numpy, pandas, scipy and h5py.
For cached historical label analyses, first run Rscript extract_cached.R OUTPUT_DIRECTORY.
Usage: python run_spatial_sensitivity.py OUTPUT_DIRECTORY
"""

from pathlib import Path
import sys, csv, re, os
import h5py
import numpy as np
import pandas as pd
from scipy import sparse, stats

out = Path(sys.argv[1])
out.mkdir(exist_ok=True, parents=True)
root = Path("data/spatial/KPMP_Visium")
manifest = pd.read_csv(root / "KPMP_Visium_DKD_samples.csv")
qc = pd.read_csv("results/spatial/kpmp_visium_slice_qc_summary.csv").set_index("sample")
repo = pd.read_csv(os.environ.get("DKD_KPMP_RECORDS_CSV") or out / "public_repository_records.csv").set_index("file_id")
diagnoses = pd.read_csv("audit_20261209/tables/kpmp_official_diagnoses.csv").set_index("redcapId")
soft_file = Path("audit_20261209/sources/GSE183456.soft.metadata.txt")
if not soft_file.exists():
    soft_file = Path("audit_20261209/sources/GSE183456.soft.txt")
sof = soft_file.read_text(encoding="utf-8-sig")
geos = {}
for s in sof.split("^SAMPLE = ")[1:]:
    acc = s.splitlines()[0]
    title = re.search(r"^!Sample_title = (.+)$", s, re.M).group(1)
    geos[title.replace("/Cortex", "-C").replace("/Medulla", "-M")] = (acc, title)
injury = ["VCAM1", "HAVCR1", "PROM1", "DCDC2"]
pt = ["LRP2", "CUBN", "SLC34A1", "SLC5A2"]
stromal = ["COL1A1", "ACTA2", "PDGFRB", "DCN"]
lipid = ["LPCAT3", "ACSL4", "ALOX5", "PPARG", "CD36", "PTGS2", "CPT1A", "FABP4"]
sen = (
    Path("data/genesets/SAUL_SEN_MAYO.gmt").read_text(encoding="utf-8-sig").strip().split("\t")[2:]
)
assert not set(stromal) & set(sen)
N = 1999
rng = np.random.default_rng(12122026)
section_results = []
nulls = {}
provenance = []
leave = []


def record(sec, don, source, endpoint, scale, nb, effect, null, nobs):
    section_results.append(
        [
            sec,
            don,
            source,
            endpoint,
            scale,
            nb,
            nobs,
            effect,
            (1 + (abs(null) >= abs(effect) - 1e-12).sum()) / (N + 1),
        ]
    )
    nulls.setdefault((source, endpoint, scale), {}).setdefault(don, []).append((effect, null))


def hex_neighbors(core, rc):
    lookup = {tuple(z): i for i, z in enumerate(rc)}
    neigh = np.zeros(len(rc), dtype=bool)
    for r, c in rc[core]:
        for dr, dc in [(0, 2), (0, -2), (1, 1), (1, -1), (-1, 1), (-1, -1)]:
            j = lookup.get((r + dr, c + dc))
            if j is not None:
                neigh[j] = True
    return neigh & ~core


def tests(sec, don, source, rc, core, lpc, lip, sen_score, fib_score):
    ring = hex_neighbors(core, rc)
    bg = ~(ring | core)
    for k in (4, 8):
        _, tile = np.unique(rc // [k, 2 * k], axis=0, return_inverse=True)
        counts = np.bincount(tile)
        ok = counts >= 4

        # Spatial block labels exchange whole blocks of stroma means, keeping each intact.
        def block_mean(vec):
            return (np.bincount(tile, weights=vec) / counts)[ok]

        x = stats.rankdata(block_mean(sen_score))
        y = stats.rankdata(block_mean(fib_score))
        x -= x.mean()
        y -= y.mean()
        den = np.linalg.norm(x) * np.linalg.norm(y)
        if len(x) >= 4 and den > 0:
            draws = rng.permuted(np.broadcast_to(y, (N, len(y))), axis=1)
            null = (draws * x).sum(axis=1) / den
            record(
                sec,
                don,
                source,
                "SenMayo_vs_stromal",
                k,
                len(x),
                x @ y / den,
                null,
                int(counts[ok].sum()),
            )
        nr = np.bincount(tile[ring], minlength=len(counts))
        nb = np.bincount(tile[bg], minlength=len(counts))
        paired = (nr >= 2) & (nb >= 2)
        if paired.sum() < 3:
            continue
        for name, v in [
            ("LPCAT3_ring_minus_background", lpc),
            ("lipid_module_ring_minus_background", lip),
        ]:
            d = (
                np.bincount(tile[ring], weights=v[ring], minlength=len(counts))[paired] / nr[paired]
                - np.bincount(tile[bg], weights=v[bg], minlength=len(counts))[paired] / nb[paired]
            )
            signs = rng.choice([-1, 1], size=(N, len(d)))
            null = (signs * d).mean(axis=1)
            record(
                sec,
                don,
                source,
                name,
                k,
                len(d),
                d.mean(),
                null,
                int((nr[paired] + nb[paired]).sum()),
            )


for m in manifest.itertuples(index=False):
    sec = m.sample_id
    don = m.participant_id
    folder = root / sec
    csvpos = list((folder / "spatial").glob("tissue_positions*csv"))
    assert len(csvpos) == 1
    pos = pd.read_csv(
        csvpos[0],
        header=0 if csvpos[0].name == "tissue_positions.csv" else None,
        names=["barcode", "tissue", "r", "c", "pxr", "pxc"],
    ).set_index("barcode")
    with h5py.File(folder / "filtered_feature_bc_matrix.h5") as f:
        g = f["matrix"]
        bc = g["barcodes"].asstr()[:]
        names = g["features/name"].asstr()[:]
        shape = g["shape"][:]
        M = sparse.csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=shape)
        libs = "|".join(
            a.decode() if isinstance(a, bytes) else str(a) for a in f.attrs.get("library_ids", [])
        )
    assert pos.index.is_unique and len(set(bc)) == len(bc) and set(bc) <= set(pos.index)
    total = np.asarray(M.sum(axis=0)).ravel().astype(float)
    keep = (total >= 200) & (np.diff(M.indptr) >= 100)
    bc = bc[keep]
    rc = pos.loc[bc, ["r", "c"]].to_numpy()
    assert len(set(map(tuple, rc))) == len(rc)
    assert len(bc) == qc.loc[sec, "n_filtered_spots"] and len(keep) == m.matrix_spots
    fid = m.source_archive[:36]
    row = repo.loc[fid]
    gid = geos.get(sec) or ("", "")
    assert (
        row.file_name == m.source_archive
        and row.package_id == m.source_url.split("/")[-2]
        and row.redcap_id == don
        and row.primary_adjudicated_category == diagnoses.loc[don, "adjudicatedCategory"]
    )
    token = re.sub(r"[^a-z0-9]", "", libs.lower())
    archived = re.sub(r"[^a-z0-9]", "", row.file_name.lower())
    pathloc = (
        "Cortex"
        if gid[1].endswith("/Cortex")
        else ("Medulla" if gid[1].endswith("/Medulla") else "")
    )
    provenance.append(
        [
            sec,
            don,
            fid,
            row.package_id,
            m.source_archive,
            m.source_url,
            libs,
            bool(token and token in archived),
            len(keep),
            len(bc),
            int(pos.loc[bc, "tissue"].sum()),
            row.redcap_id,
            row.primary_adjudicated_category,
            row.sample_type,
            diagnoses.loc[don, "enrollmentCategory"],
            gid[0],
            gid[1],
            pathloc,
        ]
    )
    gene_list = set(injury + pt + stromal + lipid + sen).intersection(names)
    # Sum duplicated symbols when present, then log-normalize to 10,000 counts per spot.
    symbols = {}
    for i, n in enumerate(names):
        if n in gene_list:
            symbols.setdefault(n, []).append(i)
    loc = sorted(i for v in symbols.values() for i in v)
    extract = M.tocsr()[loc, :][:, keep].toarray()
    il = {i: k for k, i in enumerate(loc)}
    expr = {
        g: np.log1p(1e4 * extract[[il[i] for i in ix]].sum(axis=0) / total[keep])
        for g, ix in symbols.items()
    }

    def score(genes):
        return np.mean([expr[g] for g in genes if g in expr], axis=0)

    proxy = score(injury)
    eligible = (score(pt) > 0) & (proxy > 0)
    thr = np.quantile(proxy[eligible], 0.75) if eligible.any() else np.inf
    core = eligible & (proxy >= thr)
    tests(
        sec, don, "marker_proxy", rc, core, expr["LPCAT3"], score(lipid), score(sen), score(stromal)
    )
    for g in ["LPCAT3", "ACSL4", "ALOX5"]:
        leave.append(
            [
                sec,
                don,
                g,
                stats.spearmanr(expr[g], score(lipid)).statistic,
                stats.spearmanr(expr[g], score([i for i in lipid if i != g])).statistic,
            ]
        )
    cache = out / (sec + "_cache.csv")
    if cache.exists():
        df = pd.read_csv(cache).set_index("barcode")
        assert set(df.index) == set(bc)
        df = df.loc[bc]
        s = df.PT_Injured.to_numpy()
        first = (s > 0) & (s >= np.quantile(s, 0.75))
        if first.sum() < 5:
            first[np.argsort(-s, kind="stable")[: max(5, len(s) // 4)]] = True
        tests(
            sec,
            don,
            "cached_transfer",
            rc,
            first,
            df.LPCAT3,
            df.Lipid_Reprog_Score,
            df.SenMayo_Score,
            df.Fibroblast,
        )

pd.DataFrame(
    provenance,
    columns=[
        "section",
        "participant",
        "file_uuid",
        "package_uuid",
        "archive",
        "download_url",
        "h5_library_id",
        "h5_library_token_in_archive",
        "matrix_spots",
        "qc_spots",
        "qc_spots_in_tissue",
        "repository_redcap_id",
        "adjudicated_diagnosis",
        "sample_type",
        "enrollment",
        "geo_accession",
        "geo_sample_title",
        "anatomic_region_documented_in_GEO",
    ],
).to_csv(out / "spatial_provenance.csv", index=False)
sections = pd.DataFrame(
    section_results,
    columns=[
        "section",
        "participant",
        "label_source",
        "endpoint",
        "block_array_rows",
        "eligible_blocks",
        "contributing_spots",
        "effect",
        "two_sided_randomization_p",
    ],
)
sections.to_csv(out / "spatial_block_sections.csv", index=False)
summary = []
for (source, endpoint, k), donors in nulls.items():
    obs = np.array([np.mean([x[0] for x in seq]) for seq in donors.values()])
    null = np.mean([np.mean([x[1] for x in seq], axis=0) for seq in donors.values()], axis=0)
    summary.append(
        [
            source,
            endpoint,
            k,
            len(obs),
            sum(len(s) for s in donors.values()),
            sum(obs > 0),
            np.median(obs),
            obs.mean(),
            (1 + np.sum(abs(null) >= abs(obs.mean()) - 1e-12)) / (N + 1),
        ]
    )
sumdf = pd.DataFrame(
    summary,
    columns=[
        "label_source",
        "endpoint",
        "block_array_rows",
        "participants",
        "sections",
        "positive_participants",
        "median_donor_effect",
        "mean_donor_effect",
        "two_sided_randomization_p",
    ],
)
sumdf["BH_q_within_label_source"] = sumdf.groupby(
    "label_source"
).two_sided_randomization_p.transform(lambda x: stats.false_discovery_control(x))
sumdf.to_csv(out / "spatial_block_summary.csv", index=False)
lo = pd.DataFrame(
    leave, columns=["section", "participant", "gene", "rho_inclusive", "rho_leave_one_out"]
)
lo.to_csv(out / "spatial_leave_one_out_sections.csv", index=False)
d = lo.groupby(["participant", "gene"])[["rho_inclusive", "rho_leave_one_out"]].mean().reset_index()
d.groupby("gene").agg(
    n=("rho_leave_one_out", "count"),
    median_inclusive=("rho_inclusive", "median"),
    median_leave_one_out=("rho_leave_one_out", "median"),
    n_positive_leave_one_out=("rho_leave_one_out", lambda s: (s > 0).sum()),
).to_csv(out / "spatial_leave_one_out_summary.csv")
print(sumdf.to_string(index=False))
