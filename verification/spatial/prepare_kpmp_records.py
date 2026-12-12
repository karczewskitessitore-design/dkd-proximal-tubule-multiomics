"""Project a KPMP Repository search response to the columns used by the spatial checks."""

import argparse
import csv
import json
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import Request, urlopen


SEARCH = "https://atlas.kpmp.org/spatial-viewer/search/api/as/v1/engines/atlas-repository/search.json"
COLUMNS = ("file_id", "file_name", "package_id", "redcap_id", "primary_adjudicated_category", "sample_type")


def raw_value(hit, column):
    value = hit[column]
    if isinstance(value, dict):
        value = value["raw"]
    if isinstance(value, list) and len(value) == 1:
        value = value[0]
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"Missing or ambiguous value for {column}")
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--query", type=Path, default=Path(__file__).with_name("public_repository_query.json"))
    parser.add_argument("--response", type=Path, help="Official search response previously saved as JSON; skips the HTTP request.")
    args = parser.parse_args()
    query = json.loads(args.query.read_text(encoding="utf-8-sig"))
    expected = query["filters"]["file_id"]
    if args.response:
        response = json.loads(args.response.read_text(encoding="utf-8-sig"))
    else:
        req = Request(SEARCH, data=json.dumps(query).encode(), headers={"Content-Type": "application/json"})
        try:
            with urlopen(req, timeout=60) as opened:
                response = json.load(opened)
        except HTTPError as error:
            parser.exit(1, f"KPMP returned HTTP {error.code}. Obtain the official JSON response via the KPMP Repository and pass --response.\n")
    rows = [{key: raw_value(hit, key) for key in COLUMNS} for hit in response["results"]]
    by_id = {row["file_id"]: row for row in rows}
    if len(by_id) != len(rows) or set(by_id) != set(expected):
        parser.error("Expected exactly one matching record for each file_id in the supplied query.")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    target = args.output_dir / "public_repository_records.csv"
    with target.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(by_id[file_id] for file_id in expected)
    print(f"Wrote metadata for {len(rows)} files to {target}")


if __name__ == "__main__":
    main()
