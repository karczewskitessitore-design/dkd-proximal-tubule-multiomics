"""python match_pathology.py DOWNLOADED_KPMP_WORKBOOK.xlsx OUTPUT_DIRECTORY (run from project root)"""

from pathlib import Path
import sys, hashlib, openpyxl, numpy as np, pandas as pd

p, out = Path(sys.argv[1]), Path(sys.argv[2])
rows = list(openpyxl.load_workbook(p, read_only=True, data_only=True)["Data Table"].values)
source = pd.DataFrame(rows[4:], columns=rows[3])
wanted = [
    "Participant ID",
    "Release Date",
    "Consensus Complete",
    "Cortex: Percent",
    "Medulla: Percent",
    "Cortex: Interstitial Fibrosis: Percent",
    "Cortex: Tubular Atrophy: Common Type: Percent",
    "Cortex: Interstitial Fibrosis: Uncertain",
    "Cortex: Tubular Atrophy: Uncertain",
]
source = source[wanted].dropna(subset=[wanted[0]])
m = pd.read_csv(out / "spatial_provenance.csv")
matched = (
    m[["participant"]]
    .drop_duplicates()
    .merge(
        source,
        left_on="participant",
        right_on="Participant ID",
        how="left",
        validate="one_to_one",
        indicator=True,
    )
)
matched.to_csv(out / "spatial_participant_pathology.csv", index=False)
print(matched._merge.value_counts())
print(matched["Consensus Complete"].value_counts(dropna=False))
print(matched["Cortex: Interstitial Fibrosis: Uncertain"].value_counts(dropna=False))
print(matched["Cortex: Tubular Atrophy: Uncertain"].value_counts(dropna=False))
print(matched[wanted[3:7]].apply(pd.to_numeric, errors="coerce").describe())
print(
    "Direct GEO mappings",
    m.geo_accession.notna().sum(),
    m.anatomic_region_documented_in_GEO.notna().sum(),
    "H5 to archive token",
    m.h5_library_token_in_archive.sum(),
)
print(m.loc[m.geo_accession.notna(), ["section", "geo_accession"]])
print("SHA256", hashlib.sha256(p.read_bytes()).hexdigest())
