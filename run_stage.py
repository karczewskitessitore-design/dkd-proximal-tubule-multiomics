"""Run one analysis stage using a separate, writable data and results tree."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys


def main():
    repo = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", help="Path in the repository to an R or Python analysis script")
    parser.add_argument("args", nargs=argparse.REMAINDER, help="Arguments passed to the stage")
    args = parser.parse_args()
    script = (repo / args.stage).resolve()
    allowed = (
        script.parent == repo and script.name.startswith("0")
        or (repo / "audit_20261209") in script.parents
        or (repo / "verification") in script.parents
    )
    if not allowed or not script.is_file() or script.suffix not in {".R", ".py"}:
        parser.error(f"Unknown R or Python stage: {args.stage}")
    work = Path(os.environ.get("DKD_PROJECT_ROOT") or repo).expanduser().resolve()
    if not work.is_dir():
        parser.error(f"Create the project data directory first: {work}")
    env = dict(os.environ, DKD_CODE_ROOT=str(repo))
    if script.suffix == ".R":
        executable = env.get("DKD_RSCRIPT") or shutil.which("Rscript")
        if not executable:
            parser.error("Set DKD_RSCRIPT to your Rscript executable or add it to PATH.")
        if os.name == "nt":
            # R for Windows uses native UTF-8 locale names for non-ASCII file paths.
            for key in ("LC_ALL", "LC_CTYPE", "LANG"):
                if env.get(key, "").lower() in {"c.utf-8", "c.utf8"}:
                    del env[key]
        command = [executable, "--vanilla"]
    else:
        command = [sys.executable]
    return subprocess.run([*command, str(script), *args.args], cwd=work, env=env).returncode


if __name__ == "__main__":
    raise SystemExit(main())
