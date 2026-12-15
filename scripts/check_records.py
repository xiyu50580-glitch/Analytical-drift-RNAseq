"""Validate exported summary tables using the Python standard library."""
import csv
import hashlib
from pathlib import Path

root = Path(__file__).resolve().parents[1]
def check(ok, detail):
    if not ok:
        raise ValueError(detail)

for line in (root / "SHA256SUMS").read_text().splitlines():
    digest, name = line.split("  ", 1)
    check(hashlib.sha256((root / name).read_bytes()).hexdigest() == digest, name)

def records(name):
    with (root / "results" / name).open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    result = {row["session"]: row for row in rows}
    check(len(result) == len(rows), "Duplicate session")
    return result

all_runs = records("Supplementary_File_4_session_records.csv")
fig = records("Figure1_data.csv")
check(len(all_runs)==20 and len(fig)==14, "Session count")
blocks = (root / "results/Supplementary_File_4b_pairwise_jaccard.csv").read_text().split("# ")[1:]
check(len(blocks)==2, "Matrix count")
for group, block, expected in zip(("Primary", "Replication"), blocks, (12,4)):
    runs = {n:r for n,r in all_runs.items() if r["experiment"].startswith(group)}
    done = {n for n,r in runs.items() if r["DEGs"] != "not produced"}
    check(len(done)==expected and len(runs)==expected+2, group)
    if group == "Primary":
        check(set(fig)==set(runs), "Figure 1 labels")
    for n,r in runs.items():
        if n in done:
            check(float(r["up"])+float(r["down"])==float(r["DEGs"])<=float(r["genes_tested"]), n)
        if n in fig:
            check((n in done)==(fig[n]["executed"]=="True") and r["condition"]==fig[n]["condition"], n)
            if n in done:
                for col in ("genes_tested","DEGs","up","down"):
                    check(float(r[col])==float(fig[n][col]), n+" "+col)
    rows = list(csv.reader(block.strip().splitlines()[1:]))
    names = rows[0][1:]
    check(set(names)==done and len(names)==len(done) and [r[0] for r in rows[1:]]==names, group)
    matrix = [list(map(float,r[1:])) for r in rows[1:]]
    for i,row in enumerate(matrix):
        check(len(row)==expected and row[i]==1, names[i])
        for j,x in enumerate(row):
            check(0<=x<=1 and x==matrix[j][i], names[i])
    print(group, len(done), "completed out of", len(runs))
print("Checksums and summary consistency checks passed.")
