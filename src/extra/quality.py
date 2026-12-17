import csv
import sys
from collections import defaultdict

rows = list(csv.DictReader(open(sys.argv[1])))
ref = {}
for r in csv.DictReader(open(sys.argv[2]), delimiter="\t"):
    if not r["input"] or not (r["Minimum"] or r["UB"]):
        continue
    k = f"public/{int(r['input']):03d}.graph"
    ref[k] = (int(r["Minimum"] or r["UB"]), bool(r["Minimum"]))

bad = [r for r in rows if r["valid"] != "1"]
print(f"runs: {len(rows)}, invalid: {len(bad)}")

by = defaultdict(lambda: defaultdict(list))
for r in rows:
    by[r["inst"]][r["move"]].append(r)


def best(rs):
    return min(int(r["best"]) for r in rs)


def mean(rs, f):
    return sum(float(r[f]) for r in rs) / len(rs)


win = tie = loss = 0
for k, d in by.items():
    a, b = best(d["opt"]), best(d["rand"])
    win += a < b
    tie += a == b
    loss += a > b
print(f"opt vs rand (best of seeds): better {win}, equal {tie}, "
      f"worse {loss}")

for mv in ["rand", "opt"]:
    ks = [k for k in by if k in ref]
    hit = sum(1 for k in ks if best(by[k][mv]) <= ref[k][0])
    worst = max(best(by[k][mv]) / ref[k][0] for k in ks)
    gap = sum(best(by[k][mv]) - ref[k][0] for k in ks)
    tb = mean([r for k in ks for r in by[k][mv]], "tbest")
    print(f"{mv:4}: public with reference {len(ks)}, reached "
          f"{hit}, worst ratio {worst:.3f}, total excess {gap}, "
          f"mean time to best {tb:.2f} s")

print("instances where the moves differ most:")
diff = sorted(by.items(), key=lambda kv: -abs(
    best(kv[1]["opt"]) - best(kv[1]["rand"])))
for k, d in diff[:12]:
    r = ref.get(k, ("?", False))
    print(f"  {k:20} V={d['opt'][0]['V']:>6}"
          f" rand={best(d['rand']):>6}"
          f" opt={best(d['opt']):>6} ref={r[0]}"
          f"{'' if r[1] else '*'}")
