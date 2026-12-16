#!/usr/bin/env python3
"""Score tronko-assign results: recall and misclassification per rank and cut-off.

Reads runs/<version>/results/c<cutoff>.txt, writes <out>.csv and <out>.png.
"""
import argparse
import csv
import glob
import os
import re

RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]


def levels(path):
    # positional: middle ranks can be NA (e.g. Placozoa;NA;NA;NA;Polyplacotoma)
    return [x.strip() for x in path.split(";")]


def known(x):
    return x not in ("", "NA")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--truth", required=True)
    p.add_argument("--runs", required=True)
    p.add_argument("--out", required=True)
    a = p.parse_args()

    truth = {}
    with open(a.truth) as f:
        for line in f:
            sid, path = line.rstrip("\n").split("\t", 1)
            truth[sid] = levels(path)

    rows = []
    for fn in sorted(glob.glob(os.path.join(a.runs, "*", "results", "c*.txt"))):
        version = fn.split(os.sep)[-3]
        cutoff = int(re.search(r"c(\d+)\.txt$", fn).group(1))
        assigned = {}
        with open(fn) as f:
            next(f, None)  # header
            for line in f:
                cols = line.rstrip("\n").split("\t")
                if len(cols) >= 2:
                    assigned[cols[0]] = levels(cols[1])
        for r, rank in enumerate(RANKS):
            correct = wrong = total = 0
            for sid, t in truth.items():
                if r >= len(t) or not known(t[r]):
                    continue  # true taxon unknown at this rank
                total += 1
                got = assigned.get(sid, [])  # missing read = unassigned
                if len(got) > r and known(got[r]):
                    if got[r] == t[r]:
                        correct += 1
                    else:
                        wrong += 1
            rows.append(dict(version=version, cutoff=cutoff, rank=rank, n=total,
                             recall=correct / total if total else 0,
                             misclassification=wrong / total if total else 0))

    with open(a.out + ".csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {a.out}.csv")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed: skipped plot")
        return
    fig, axes = plt.subplots(2, 4, figsize=(16, 8))
    for ax, rank in zip(axes.flat, RANKS):
        for version in sorted({r["version"] for r in rows}):
            pts = sorted((r for r in rows if r["rank"] == rank and r["version"] == version),
                         key=lambda r: r["cutoff"])
            ax.plot([r["misclassification"] for r in pts], [r["recall"] for r in pts],
                    marker="o", label=version)
        ax.set_title(rank)
        ax.set_xlabel("misclassification rate")
        ax.set_ylabel("recall")
        ax.legend()
    axes.flat[-1].axis("off")
    fig.tight_layout()
    fig.savefig(a.out + ".png", dpi=150)
    print(f"wrote {a.out}.png")


if __name__ == "__main__":
    main()
