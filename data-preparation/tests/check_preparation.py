"""Compare R and Python on synthetic data only. Requires Rscript on PATH."""
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.reader(f))


def compare(modified):
    with TemporaryDirectory() as temp:
        cwd = Path(temp)
        source = ROOT / "psychometrics-demo"
        folder = cwd / source.name
        folder.mkdir()
        book = "demo_codebook.csv"
        (folder/book).write_bytes((source/book).read_bytes())
        data = folder / "demo_responses.csv"
        rows = read(source/data.name)
        if modified:
            rows[2][0] = rows[1][0]
            rows[3][2] = ""
            rows[4][7] = "9"
            rows[5][2:] = ["2"]*15
            rows[6][0] = ""
        with data.open("w", encoding="utf-8", newline="") as f:
            csv.writer(f).writerows(rows)
        results = []
        for exe, script, prefix in [(sys.executable, "python/01_data_preparation.py", "python"),
                                    ("Rscript", "R/01_data_preparation.R", "R")]:
            subprocess.run([exe, str(ROOT/script)], cwd=cwd, check=True)
            dest, = (cwd/"outputs").glob(prefix+"_*")
            results.append((read(dest/"scored.csv"), sorted(read(dest/"issues.csv")[1:])))
            assert read(data) == rows
        assert results[0] == results[1]
        scores, flags = results[0]
        assert len(scores) == 601 and scores[1][-3:] == ["18", "15", "14"]
        if modified:
            assert scores[3][-3] == scores[4][-2] == ""
            assert scores[5][-3:] == ["12"]*3
            assert flags == [["1","id","duplicate_id"], ["2","id","duplicate_id"],
                             ["3","item_01","missing"], ["4","item_06","invalid"],
                             ["5","*","constant_raw"], ["6","id","missing_id"]]
        else:
            assert not flags


compare(False)
compare(True)
print("All checks passed.")
