import csv
import sys
from collections import defaultdict
from statistics import mean

CUT = 3000  # Chosen on seeds 1-2: opt when reduced |V| >= CUT
DEN = 2.0  # Chosen on seeds 3-7: opt when reduced E/V < DEN

ref = {}
for r in csv.DictReader(open(sys.argv[2]), delimiter="\t"):
    if r["input"] and (r["Minimum"] or r["UB"]):
        k = f"public/{int(r['input']):03d}.graph"
        ref[k] = int(r["Minimum"] or r["UB"])

rows = list(csv.DictReader(open(sys.argv[1])))
bad = sum(r["valid"] != "1" for r in rows)
print(f"runs {len(rows)}, invalid {bad}")
res = defaultdict(lambda: defaultdict(list))
V = {}
D = {}
for r in rows:
    res[r["inst"]][r["move"]].append(int(r["best"]))
    V[r["inst"]] = int(r["V"])
    D[r["inst"]] = int(r["E"]) / max(int(r["V"]), 1)
ks = sorted(res)
pub = [k for k in ks if k in ref]
seeds = len(res[ks[0]]["rand"])


def pick(k, s):
    if s == "size":
        return "opt" if V[k] >= CUT else "rand"
    if s == "dens":
        return "opt" if V[k] and D[k] < DEN else "rand"
    if s == "oracle":
        return min(("rand", "opt"), key=lambda m: mean(res[k][m]))
    return s


print(f"{seeds} seeds per instance and move; per-run averages:")
print("strategy  mean total FVS  runs at best known  mean excess")
for s in ["rand", "opt", "size", "dens", "oracle"]:
    tot = sum(mean(res[k][pick(k, s)]) for k in ks)
    hit = sum(sum(x <= ref[k] for x in res[k][pick(k, s)])
              for k in pub)
    exc = sum(mean(res[k][pick(k, s)]) - ref[k] for k in pub)
    print(f"{s:8} {tot:14.1f} {hit:9}/{seeds * len(pub)} {exc:12.1f}")

w = sum(mean(res[k]["opt"]) < mean(res[k]["rand"]) for k in ks)
l = sum(mean(res[k]["opt"]) > mean(res[k]["rand"]) for k in ks)
print(f"\nopt vs rand on mean over seeds: better {w}, worse {l}, "
      f"equal {len(ks) - w - l}")
for lo, hi in [(0, 500), (500, 1000), (1000, CUT), (CUT, 10**9)]:
    b = [k for k in ks if lo <= V[k] < hi]
    w = sum(mean(res[k]["opt"]) < mean(res[k]["rand"]) for k in b)
    l = sum(mean(res[k]["opt"]) > mean(res[k]["rand"]) for k in b)
    d = sum(mean(res[k]["opt"]) - mean(res[k]["rand"]) for k in b)
    print(f"  reduced |V| [{lo},{hi}): {len(b):3} inst, opt better "
          f"{w:2}, worse {l:2}, total change {d:+.1f}")
for lo, hi in [(0, 1.75), (1.75, DEN), (DEN, 3), (3, 99)]:
    b = [k for k in ks if V[k] and lo <= D[k] < hi]
    w = sum(mean(res[k]["opt"]) < mean(res[k]["rand"]) for k in b)
    l = sum(mean(res[k]["opt"]) > mean(res[k]["rand"]) for k in b)
    d = sum(mean(res[k]["opt"]) - mean(res[k]["rand"]) for k in b)
    print(f"  reduced E/V [{lo},{hi}): {len(b):3} inst, opt better "
          f"{w:2}, worse {l:2}, total change {d:+.1f}")
