"""Rebuild the charge-two search and verify the single surviving class."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solve", action="store_true", help="recompute all real-root searches")
    args = parser.parse_args()
    if not __debug__:
        parser.error("the exact checkers require assertions to be enabled")
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        evidence = work / "evidence"
        evidence.mkdir()
        def run(script, *arguments):
            subprocess.run([sys.executable, "-E", str(ROOT / "improvements" / script), *arguments],
                           cwd=work, check=True)
        def read(name):
            return json.loads((evidence / name).read_text())

        run("wave10/active_cover.py")
        run("wave18/flats.py", "2", "2")
        run("wave18/prepare_c2.py")
        manifest = "wave18-systems-c2.json"
        expected = json.loads((ROOT / "evidence" / manifest).read_text())
        generated = read(manifest)
        assert generated["records"] == expected["records"] and generated["systems"] == 40
        if args.solve:
            run("wave19/run_c2.py")
        else:
            # Archived certificates are bound to the original, timestamped input bytes.
            shutil.copytree(ROOT / "evidence", evidence, dirs_exist_ok=True)
        run("wave19/verify_c2.py")
        result = read("wave19-completion-c2.json")
        assert (result["branches"], result["real_roots"], result["classes"]) == (40, 288, 1)
        assert result["representatives"][0]["minimum_coefficients"] == ["4/3"]
        print("40 systems, 288 real roots, one isometry class, gap 2/3.")


if __name__ == "__main__":
    main()
