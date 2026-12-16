"""Screen raw ordinal responses. Run from the repository root."""
import csv
from collections import Counter
from pathlib import Path
import sys
import tempfile
import re

# Only normalize item responses. Never change IDs, group labels or keys.
_DIGITS = str.maketrans("٠١٢٣٤٥٦٧٨٩۰۱۲۳۴۵۶۷۸۹٫", "01234567890123456789.")


def response_code(value):
    text = value.translate(_DIGITS)
    return re.sub(r"^(-?[0-9]+)\.0+$", r"\1", text)



def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        names, *rows = csv.reader(f, strict=True)
    if (not rows or len(set(names)) != len(names) or "" in names
            or any(len(row) != len(names) for row in rows)):
        raise ValueError(f"Check headers, row lengths and sample size in {path}")
    return names, [dict(zip(names, (x.strip(" \t") for x in row))) for row in rows]


def prepare(folder, require_ids=False):
    names, rows = read(folder / "demo_responses.csv")
    headers, book = read(folder / "demo_codebook.csv")
    if not {"variable", "factor", "reverse", "values"} <= set(headers):
        raise ValueError("Missing codebook columns")
    variables = [b["variable"] for b in book]
    if len(set(variables)) != len(book) or set(names) != set(variables) or "id" not in names:
        raise ValueError("Check variable names in both files")
    items = {}
    factors = {}
    for b in book:
        key, factor = b["variable"], b["factor"]
        if key in ("id", "group") and not factor:
            continue
        levels = b["values"].split("|")
        numbers = list(map(int, levels))
        if (not factor or key in ("id", "group") or b["reverse"] not in ("yes", "no")
                or len(levels) < 2 or levels != list(map(str, numbers))
                or any(y-x != 1 for x, y in zip(numbers, numbers[1:]))):
            raise ValueError(f"Invalid codebook entry: {key}")
        items[key] = (levels, b["reverse"] == "yes")
        factors.setdefault(factor, []).append(key)
    if not items:
        raise ValueError("No items")
    totals = ["sum_" + k for k in factors]
    if set(totals) & set(names):
        raise ValueError("Score name collision")
    ids = Counter(r["id"] for r in rows)
    scored, issues = [], []
    for index, row in enumerate(rows, 1):
        out = row.copy()
        if not row["id"] or ids[row["id"]] > 1:
            issues.append([index, "id", "missing_id" if not row["id"] else "duplicate_id"])
        normalized = []
        for k, (levels, reverse) in items.items():
            value = response_code(row[k])
            normalized.append(value)
            if value not in levels:
                issues.append([index, k, "missing" if value in ("", "NA") else "invalid"])
                out[k] = None
            else:
                out[k] = int(levels[0])+int(levels[-1])-int(value) if reverse else int(value)
        if all(out[k] is not None for k in items) and len(set(normalized)) == 1:
            issues.append([index, "*", "constant_raw"])
        for factor, keys in factors.items():
            values = [out[k] for k in keys]
            out["sum_"+factor] = None if None in values else sum(values)
        scored.append([out[k] for k in names + totals])
    Path("outputs").mkdir(exist_ok=True)
    dest = Path(tempfile.mkdtemp(dir="outputs", prefix="python_"))
    for file, header, data in [("scored", names + totals, scored),
                               ("issues", ["record", "variable", "issue"], issues)]:
        with (dest / (file+".csv")).open("x", encoding="utf-8", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(header)
            writer.writerows(data)
    if require_ids and any(not key or count>1 for key,count in ids.items()):
        raise SystemExit(f"Resolve missing or duplicate IDs before analysis. Review {dest / 'issues.csv'}")
    print(f"{len(rows)} records, {len(issues)} flags. {dest}")


if __name__ == "__main__":
    prepare(Path(sys.argv[1] if len(sys.argv) > 1 else "psychometrics-demo"), "--require-ids" in sys.argv[2:])
