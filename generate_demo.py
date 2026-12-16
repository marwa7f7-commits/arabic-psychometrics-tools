"""Generate and verify a fictional ordinal dataset. Python 3.9+, standard library."""
import csv
import random
from bisect import bisect_right
from math import sqrt
from pathlib import Path
from statistics import variance

HERE = Path(__file__).resolve().parent
DATA = HERE / "demo_responses.csv"
BOOK = HERE / "demo_codebook.csv"
ITEMS = [f"item_{i:02}" for i in range(1, 16)]
LOADINGS = (.60, .65, .70, .75, .80)
CUTS = (-1.2, -.4, .4, 1.2)
SEED = 20261216


def generate():
    rng = random.Random(SEED)
    with DATA.open("x", encoding="utf-8", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["id", "group", *ITEMS])
        for i in range(600):
            common = rng.gauss(0, 1)
            factors = [sqrt(.35)*common + sqrt(.65)*rng.gauss(0, 1)
                       for _ in range(3)]
            row = []
            for factor in factors:
                for j, loading in enumerate(LOADINGS):
                    response = loading*factor + sqrt(1-loading**2)*rng.gauss(0, 1)
                    score = 1 + bisect_right(CUTS, response)
                    row.append(6-score if j == 4 else score)
            writer.writerow([f"S{i+1:03}", "AB"[i % 2], *row])


def verify():
    with BOOK.open(encoding="utf-8-sig") as file:
        book = list(csv.DictReader(file))
    with DATA.open(encoding="utf-8-sig") as file:
        reader = csv.DictReader(file)
        if reader.fieldnames != [r["variable"] for r in book] or reader.fieldnames != ["id","group",*ITEMS]:
            raise ValueError("Unexpected columns")
        rows = list(reader)
    if len(rows) != 600 or len({r["id"] for r in rows if r["id"]}) != 600:
        raise ValueError("Invalid IDs or sample size")
    reverse = {r["variable"] for r in book if r["reverse"] == "yes"}
    if reverse != set(ITEMS[4::5]):
        raise ValueError("Check reverse keys")
    for group in "AB":
        sample = [r for r in rows if r["group"] == group]
        if len(sample) != 300 or any(None in r for r in sample):
            raise ValueError("Invalid group or extra field")
        for item in ITEMS:
            if {r[item] for r in sample} != set("12345"):
                raise ValueError(f"Check categories in {group}, {item}")
    for factor in ("F1", "F2", "F3"):
        keys = [r["variable"] for r in book if r["factor"] == factor]
        if len(keys) != 5:
            raise ValueError("Check subscale length")
        columns = [[6-int(r[k]) if k in reverse else int(r[k]) for r in rows] for k in keys]
        totals = [sum(row) for row in zip(*columns)]
        alpha = 5/4 * (1-sum(map(variance, columns))/variance(totals))
        print(f"{factor}: raw alpha = {alpha:.4f}")


if __name__ == "__main__":
    if not DATA.exists():
        generate()
    verify()
