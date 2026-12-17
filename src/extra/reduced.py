import csv
import sys
from collections import defaultdict

ref = {}
for r in csv.DictReader(open(sys.argv[3]), delimiter="\t"):
    if r["input"] and (r["Minimum"] or r["UB"]):
        k = f"public/{int(r['input']):03d}.graph"
        ref[k] = int(r["Minimum"] or r["UB"])

runs = {}
for tag, path in [("plain", sys.argv[1]), ("red", sys.argv[2])]:
    rows = list(csv.DictReader(open(path)))
    bad = sum(r["valid"] != "1" for r in rows)
    print(f"{tag}: runs {len(rows)}, invalid {bad}")
    by = defaultdict(lambda: defaultdict(list))
    for r in rows:
        by[r["inst"]][r["move"]].append(r)
    runs[tag] = by


def best(tag, k, mv):
    return min(int(r["best"]) for r in runs[tag][k][mv])


def tbest(tag, k, mv):
    rs = runs[tag][k][mv]
    return min(rs, key=lambda r: int(r["best"]))["tbest"]


ks = sorted(runs["red"])
pub = [k for k in ks if k in ref]
print("\nsetting      total FVS  reached/97  excess  worst")
for mv in ["rand", "opt"]:
    for tag in ["plain", "red"]:
        tot = sum(best(tag, k, mv) for k in ks)
        hit = sum(best(tag, k, mv) <= ref[k] for k in pub)
        exc = sum(best(tag, k, mv) - ref[k] for k in pub)
        wr = max(best(tag, k, mv) / ref[k] for k in pub)
        print(f"{mv:4} {tag:6} {tot:10} {hit:8} {exc:9} {wr:7.3f}")

print("\nreduced vs plain, per instance (best of seeds):")
for mv in ["rand", "opt"]:
    w = sum(best("red", k, mv) < best("plain", k, mv) for k in ks)
    l = sum(best("red", k, mv) > best("plain", k, mv) for k in ks)
    print(f"  {mv:4}: better {w}, worse {l}, equal {len(ks) - w - l}")

w = sum(best("red", k, "opt") < best("red", k, "rand") for k in ks)
l = sum(best("red", k, "opt") > best("red", k, "rand") for k in ks)
print(f"with reductions, opt vs rand: better {w}, worse {l}")

print("\nlargest gains from reducing (opt):")
g = sorted(ks, key=lambda k: best("red", k, "opt")
           - best("plain", k, "opt"))
for k in g[:8]:
    r = runs["red"][k]["opt"][0]
    print(f"  {k:20} V {r['V0']:>6} -> {r['V']:>6}: "
          f"{best('plain', k, 'opt')} -> {best('red', k, 'opt')}"
          f" ref={ref.get(k, '?')}")
