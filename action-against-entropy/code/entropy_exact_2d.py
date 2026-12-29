"""Exact entropy of the labelled causal set of n = 6 points sprinkled in a flat 2D diamond, by enumeration. Seconds."""
import itertools, math
from collections import Counter
n = 6; Q = list(itertools.permutations(range(n))); index = {p: k for k, p in enumerate((i, j) for i in range(n) for j in range(n) if i != j)}
orders = Counter(tuple((i, j) for i in range(n) for j in range(i+1, n) if p[i] < p[j]) for p in Q)
C = Counter()
for rel, m in orders.items():
    for s in Q: C[sum(1 << index[s[i], s[j]] for i, j in rel)] += m
T = sum(C.values()); print("H =", -sum(c/T*math.log(c/T) for c in C.values()))
