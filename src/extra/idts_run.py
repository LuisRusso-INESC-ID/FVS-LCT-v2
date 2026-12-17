#!/usr/bin/env python3
"""Run patched IDTS on one PACE 2016 graph; print a CSV row.

Self-loop vertices are removed before the run (IDTS ignores
loops) and added back to its FVS, which is then checked to leave
a forest in the original graph.
Usage, as fvs: idts_run.py graph move seed tX, with move idts
(perturbation off, as distributed) or idtsP (on, as published).
"""
import os
import subprocess
import sys
import tempfile

# The original IDTS code of Sun et al. (PeerJ CS supplement),
# patched only for a budget, seed and perturbation flag; not
# included here.
BIN = os.environ.get("IDTS", "idts")


def read(path):
    edges, loops, n = [], set(), 0
    for line in open(path):
        p = line.split()
        if len(p) != 2 or not p[0].isdigit():
            continue
        u, v = int(p[0]), int(p[1])
        n = max(n, u + 1, v + 1)
        if u == v:
            loops.add(u)
        else:
            edges.append((u, v))
    return n, edges, loops


def forest(edges, fvs):
    up = {}

    def find(x):
        while up.get(x, x) != x:
            up[x] = up.get(up[x], up[x])
            x = up[x]
        return x

    for u, v in edges:
        if u in fvs or v in fvs:
            continue
        a, b = find(u), find(v)
        if a == b:
            return False
        up[a] = b
    return True


def main():
    path, move, seed, secs = sys.argv[1:5]
    pert = "1" if move == "idtsP" else "0"
    secs = secs.lstrip("t")
    n, edges, loops = read(path)
    kept = [(u, v) for u, v in edges
            if u not in loops and v not in loops]
    with tempfile.NamedTemporaryFile("w", suffix=".dat",
                                     delete=False) as f:
        f.write(f"{n} {len(kept)}\n")
        f.writelines(f"{u + 1} {v + 1}\n" for u, v in kept)
    try:
        out = subprocess.run([BIN, f.name, secs, seed, pert],
                             capture_output=True, text=True,
                             cwd=tempfile.gettempdir()).stdout
    finally:
        os.unlink(f.name)
    lines = out.splitlines()
    best = tbest = ttot = None
    fvs = set()
    for i, ln in enumerate(lines):
        if ln.startswith("The optimal objective value = "):
            best = int(ln.split("=")[1])
        if ln.startswith("The Best FVS is"):
            fvs = {int(x) for x in lines[i + 1].split()}
        if ln.startswith("FindBestTime:"):
            tbest = float(ln.split()[1])
        if ln.startswith("TotalTime:"):
            ttot = float(ln.split()[1])
    used = {x for e in edges for x in e} | loops
    if best is None:
        print(f"V0={len(used)} best=-1 valid=0")
        return
    if not fvs and best == n:
        fvs = set(range(n))
    ok = len(fvs) == best and forest(edges, fvs | loops)
    size = len((fvs & used) | loops)
    mv = "idts" if pert == "0" else "idtsP"
    print(f"V0={len(used)} V={len(used)} E={len(edges)} tred=0 "
          f"move={mv} best={size} tbest={tbest} time={ttot} "
          f"ops=0 valid={int(ok)} steps=0")


main()
