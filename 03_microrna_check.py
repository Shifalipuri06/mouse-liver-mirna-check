"""Step 3: how many matches can we trust, and are the microRNA matches real?

python 03_microrna_check.py data
"""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

LIMIT = 0.05          # accept a list in which about 5% may be wrong
SHORTEST = 6          # shorter pieces fit too many RNAs and have too few fakes to check them


def cutoff(t):
    """Lowest score at which fakes are at most 5% of the real matches above it (None if there is none)."""
    t = t.sort_values(["score", "fake"], ascending=[False, False])
    fakes, reals = t.fake.cumsum(), (1 - t.fake).cumsum()
    good = t[(fakes + 1) / reals.clip(lower=1) <= LIMIT]
    return good.score.min() if len(good) else None


def load(folder, size):
    t = pd.read_csv(folder / f"matches_{size}.csv", keep_default_na=False)
    return t[t.piece.str.len() >= SHORTEST]


folder = Path(sys.argv[1] if len(sys.argv) > 1 else "data")
small, large = load(folder, "small"), load(folder, "large")
runs = list(large.run.unique())

print("1) Matches we can trust in each run (at most 5% wrong)")
limits, trusted = {}, []
for run in runs:
    counts = []
    for t in (small, large):
        one = t[t.run == run]
        c = cutoff(one)
        counts.append(one[(one.score >= c) & (one.fake == 0)] if c is not None else one[:0])
    limits[run] = cutoff(large[large.run == run])
    trusted.append(counts[1])
    print(f"   {run}: small list {counts[0].piece.nunique():3} different pieces, large list {counts[1].piece.nunique():3}  (score limit {limits[run]:.1f})")
trusted = pd.concat(trusted)

print("\n2) Large list, scans above the score limit, by RNA family (all runs)")
over = large[large.score >= large.run.map(limits)]
order = ["18S/28S rRNA", "tRNA", "mitochondrial", "5S/5.8S rRNA", "sn/snoRNA", "microRNA"]
table = over[over.family.isin(order)].groupby(["family", "fake"]).size().unstack(fill_value=0).reindex(order, fill_value=0)
table.columns = ["real", "fake"]
print(table.to_string())

print("\n3) Is any microRNA match safe when microRNAs are judged on their own?")
for run in runs:
    one = large[(large.run == run) & (large.family == "microRNA")]
    c = cutoff(one)
    n = 0 if c is None else int(((one.score >= c) & (one.fake == 0)).sum())
    print(f"   {run}: real {int((one.fake == 0).sum())}, fake {int(one.fake.sum())}, safe {n}")

print("\n4) Scans that look like microRNA with the small list: what are they with the large list?")
looks = small[(small.family == "microRNA") & (small.fake == 0) & (small.score >= small.run.map(limits))]
both = looks.merge(large, on=["run", "scan"], how="left", suffixes=("", "_large"))


def fate(r):
    if r.fake_large == 1: return "a fake piece fits better"
    if r.family_large == "microRNA": return "still microRNA only"
    if "microRNA" in r.family_large: return "microRNA or another RNA"
    return "another RNA fits better"


both["now"] = both.apply(fate, axis=1)
print(both.now.value_counts().to_string())
both[["run", "scan", "minutes", "mz", "charge", "piece", "mark", "score", "now", "piece_large", "mark_large", "score_large", "family_large"]] \
    .sort_values(["run", "scan"]).to_csv(folder / "microrna_lookalikes.csv", index=False)

pieces = trusted.groupby(["piece", "five_end", "three_end", "mark", "family"]).agg(
    runs=("run", lambda r: " ".join(sorted(set(r)))), mice=("run", lambda r: len({x[-1] for x in r})), scans=("scan", "size"),
    minutes=("minutes", "median"), best_score=("score", "max")).reset_index()
# isolated microRNA rows are kept in the table but flagged: as a group they fail check 3
pieces["note"] = (pieces.family == "microRNA").map({True: "microRNA only: not safe", False: ""})
pieces.sort_values(["mice", "best_score"], ascending=False).round(2).to_csv(folder / "trusted_pieces.csv", index=False)
print(f"\nDifferent pieces found in all 3 mice: {pieces[(pieces.mice == 3) & (pieces.note == '')].piece.nunique()}")

plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
REAL, FAKE = "#2a78d6", "#a5a39c"
fig, ax = plt.subplots(figsize=(8, 4.6))
y = range(len(order))
bars = [ax.barh([i - 0.19 for i in y], table.real, 0.34, color=REAL, label="Real pieces"),
        ax.barh([i + 0.19 for i in y], table.fake, 0.34, color=FAKE, label="Fake (shuffled) pieces")]
for b in bars:
    ax.bar_label(b, padding=4)
ax.set_yticks(list(y), order)
ax.invert_yaxis()
ax.set_xlabel("MS2 scans above the score limit, all 6 runs")
ax.set_title("microRNA matches are no better than chance", loc="left", weight="bold")
ax.legend(frameon=False, loc="lower right")
fig.tight_layout()
fig.savefig(folder / "families.png", dpi=150)
print("Saved trusted_pieces.csv, microrna_lookalikes.csv and families.png in", folder)
