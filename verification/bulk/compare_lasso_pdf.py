"""Use after locked_bulk_checks.R, from the project root, with the evidence directory as argv[1]."""
import csv
import hashlib
from pathlib import Path
import re
import sys
import zlib


def page_stream(pdf):
    data = Path(pdf).read_bytes()
    # These two R-generated, single-page PDFs store /Contents as an indirect object.
    obj = re.search(rb"/Contents\s+(\d+)\s+0\s+R", data).group(1)
    pattern = rb"(?m)^" + obj + rb" 0 obj\s*<<\s*/Length\s+(\d+)\s+/Filter\s*/FlateDecode\s*>>\s*stream\r?\n"
    match = re.search(pattern, data)
    start = match.end()
    return zlib.decompress(data[start:start+int(match.group(1))])


def main(directory):
    old = Path("results/bulk_ml/01_lasso_cv_curve.pdf")
    new = directory / "lasso_reconstructed.pdf"
    a, b = page_stream(old), page_stream(new)
    equal = a == b
    with (directory / "lasso_curve_content_comparison.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["comparison","archive_bytes","reconstructed_bytes","archive_content_sha256","reconstructed_content_sha256","identical"])
        w.writerow(["uncompressed PDF /Contents stream",len(a),len(b),hashlib.sha256(a).hexdigest(),hashlib.sha256(b).hexdigest(),equal])
    if not equal:
        raise ValueError("Newly rendered page drawing commands differ from the archived page.")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
