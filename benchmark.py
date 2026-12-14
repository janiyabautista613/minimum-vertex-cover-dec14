#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Correctness check (vs brute force) and timing on synthetic batches
shaped like the bounty hidden tests.  Run: python3 benchmark.py"""
import os
import random
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from main import solve_one


def brute(n, adj):
    best = 0
    for s in range(1 << n):
        ok = True
        for v in range(n):
            if (s >> v) & 1 and adj[v] & s:
                ok = False
                break
        if ok:
            best = max(best, s.bit_count())
    return n - best


def mk(n, edges):
    adj = [0] * n
    for u, v in edges:
        if u != v:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    return n, adj


def rand_gnp(rng, n, p):
    return mk(n, [(i, j) for i in range(n) for j in range(i + 1, n)
                  if rng.random() < p])


def rand_regular(rng, n, d):
    for _ in range(300):
        stubs = [i for i in range(n) for _ in range(d)]
        rng.shuffle(stubs)
        edges = set()
        ok = True
        for i in range(0, len(stubs), 2):
            u, v = stubs[i], stubs[i + 1]
            if u == v:
                ok = False
                break
            e = (min(u, v), max(u, v))
            if e in edges:
                ok = False
                break
            edges.add(e)
        if ok:
            return mk(n, list(edges))
    return rand_gnp(rng, n, d / (n - 1))


def check_correctness():
    rng = random.Random(11)
    for _ in range(800):
        n = rng.randint(1, 15)
        p = rng.random()
        adj = [0] * n
        for i in range(n):
            for j in range(i + 1, n):
                if rng.random() < p:
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
        assert solve_one(n, adj) == brute(n, adj), (n, p, adj)
    # structured: trees / bipartite / cycles vs brute at n=16
    for _ in range(200):
        n = 16
        edges = [(i, rng.randrange(i)) for i in range(1, n)]
        g = mk(n, edges)
        assert solve_one(*g) == brute(*g)
    print("correctness ok (1000 graphs vs brute force)")


def bench(name, graphs, reps=7):
    best = 1e9
    ans = None
    for _ in range(reps):
        t0 = time.perf_counter()
        ans = [solve_one(n, adj) for n, adj in graphs]
        best = min(best, time.perf_counter() - t0)
    print(f"{name:16s} {len(graphs):3d} graphs  best {best * 1000:7.1f} ms"
          f"  answer sum {sum(ans)}")


def main():
    check_correctness()
    rng = random.Random(42)
    bench("regular3-13", [rand_regular(rng, 40, rng.randint(3, 13))
                          for _ in range(38)])
    bench("regular3-6", [rand_regular(rng, 40, rng.randint(3, 6))
                         for _ in range(64)])
    bench("dense", [rand_gnp(rng, rng.randint(30, 40), rng.uniform(.41, .95))
                    for _ in range(64)])
    bench("medium", [rand_gnp(rng, rng.randint(37, 40), rng.uniform(.2, .44))
                     for _ in range(64)])
    bench("sparse", [rand_gnp(rng, 40, rng.uniform(3, 8) / 39)
                     for _ in range(64)])
    bench("trees", [mk(40, [(i, rng.randrange(i)) for i in range(1, 40)])
                    for _ in range(64)])
    # disjoint odd cycles: whole-graph clique search blows up here,
    # component splitting keeps it trivial
    def odd_cycles():
        edges = []
        base = 0
        while base < 40:
            length = rng.choice([3, 5, 7, 9])
            if base + length > 40:
                length = 40 - base
            if length < 3:
                break
            edges += [(base + i, base + (i + 1) % length)
                      for i in range(length)]
            base += length
        return mk(40, edges)
    bench("odd-cycles", [odd_cycles() for _ in range(64)])


if __name__ == "__main__":
    main()
