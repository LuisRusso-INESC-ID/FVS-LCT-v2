"""Generate synthetic graphs in the PACE 2016 format.

Usage: python3 gen.py KIND N PARAM SEED > file.graph

KIND er: G(N, M) with M = round(PARAM * N / 2), mean degree PARAM.
KIND rrg: random PARAM-regular graph on N vertices, from the
  configuration model with loops and multi-edges removed by
  random edge switches.
KIND grid: grid with PARAM rows and N / PARAM columns.
Vertices are numbered from 1; one edge "u v" per line.
"""
import random
import sys


def er(n, c, rng):
    m = round(c * n / 2)
    edges = set()
    while len(edges) < m:
        u, v = rng.randrange(n), rng.randrange(n)
        if u != v:
            edges.add((min(u, v), max(u, v)))
    return sorted(edges)


def bad(e, seen):
    u, v = e
    return u == v or (min(u, v), max(u, v)) in seen


def rrg(n, d, rng):
    stubs = [v for v in range(n) for _ in range(d)]
    rng.shuffle(stubs)
    edges = list(zip(stubs[0::2], stubs[1::2]))
    while True:
        seen, todo = set(), []
        for i, e in enumerate(edges):
            if bad(e, seen):
                todo.append(i)
            else:
                seen.add((min(e), max(e)))
        if not todo:
            return sorted((min(e), max(e)) for e in edges)
        for i in todo:
            j = rng.randrange(len(edges))
            (a, b), (c, e) = edges[i], edges[j]
            edges[i], edges[j] = (a, c), (b, e)


def grid(n, w, rng):
    cols = n // w
    edges = []
    for r in range(w):
        for c in range(cols):
            x = r * cols + c
            if c + 1 < cols:
                edges.append((x, x + 1))
            if r + 1 < w:
                edges.append((x, x + cols))
    return edges


def main():
    kind, n, par, seed = sys.argv[1:5]
    rng = random.Random(int(seed))
    f = {"er": er, "rrg": rrg, "grid": grid}[kind]
    p = float(par) if kind == "er" else int(par)
    for u, v in f(int(n), p, rng):
        print(u + 1, v + 1)


if __name__ == "__main__":
    main()
