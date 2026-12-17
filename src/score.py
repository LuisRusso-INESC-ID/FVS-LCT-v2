"""Score result files against the known optima.

Usage: python3 score.py FILE[:MOVE[:LABEL]] ...

Each argument is a results CSV, optionally restricted to one
move and given a label. For each method it prints the total
(sum over instances of the mean best over seeds), the runs
that reach the known optimum, and the excess over the optima;
then, for each method after the first, the instances where
the first is better and worse, by the mean over seeds.
"""
import csv
import os
import sys
from collections import defaultdict
from statistics import mean

OPT = os.path.join(os.path.dirname(__file__), "..", "data", "optima")


def optima():
    ref = {}
    with open(os.path.join(OPT, "kiljan-approximation.csv")) as f:
        for r in csv.DictReader(f):
            kind, k = r["test"].split("_")
            if not r["opt"].strip():
                continue
            name = str(int(k))
            if kind == "public":
                name = f"{int(k):03d}"
            ref[f"{kind}/{name}.graph"] = int(r["opt"])
    with open(os.path.join(OPT, "iwata-imanishi-result.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["input"].strip() and r["Minimum"].strip():
                key = f"public/{int(r['input']):03d}.graph"
                ref[key] = int(r["Minimum"])
    return ref


def load(arg):
    path, move, label = (arg.split(":") + [None, None])[:3]
    best = defaultdict(list)
    with open(path) as f:
        for r in csv.DictReader(f):
            if move is None or r["move"] == move:
                best[r["inst"]].append(int(r["best"]))
    return label or move or os.path.basename(path), best


def main():
    ref = optima()
    methods = [load(a) for a in sys.argv[1:]]
    insts = set.intersection(*(set(b) for _, b in methods))
    known = [i for i in insts if i in ref]
    means = []
    print(f"{len(insts)} instances, {len(known)} with optimum")
    for label, best in methods:
        m = {i: mean(best[i]) for i in insts}
        hits = sum(x == ref[i] for i in known for x in best[i])
        runs = sum(len(best[i]) for i in known)
        excess = sum(m[i] - ref[i] for i in known)
        print(f"{label:16s} total {sum(m.values()):10.1f}"
              f"  at optimum {hits}/{runs}  excess {excess:.1f}")
        means.append(m)
    first = methods[0][0]
    for (label, _), m in zip(methods[1:], means[1:]):
        b = sum(means[0][i] < m[i] for i in insts)
        w = sum(means[0][i] > m[i] for i in insts)
        print(f"{first} vs {label}: better {b}, worse {w}")


if __name__ == "__main__":
    main()
