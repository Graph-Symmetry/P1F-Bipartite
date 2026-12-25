"""python diagonals.py n : all maps d of n points to themselves up to renaming, with n*n mod 3 fixed points modulo 3, to rot<n>.txt.
d(x) = L(x,x) for a square with L(x,y)=z => L(y,z)=x. (Triples (x,x,x) are the only ones fixed by the rotation, so their
number is n*n modulo 3.) Check: the sum of 1/|Aut| over ALL maps must be n^n/n!."""
import sys
from fractions import Fraction
from functools import lru_cache
from math import factorial
n = int(sys.argv[1])

@lru_cache(None)
def trees(k):                                   # rooted trees with k points, as sorted tuples of subtrees
    return [t for t in forests(k - 1, k - 1)]
@lru_cache(None)
def size(t): return 1 + sum(size(s) for s in t)
@lru_cache(None)
def forests(total, mx):                         # multisets of trees, largest size <= mx, as sorted tuples
    if total == 0: return [()]
    out = []
    def rec(left, k, i, cur):
        if left == 0: out.append(tuple(sorted(cur))); return
        while k > 0:
            if k <= left:
                T = trees(k)
                for j in range(i, len(T)): rec(left - k, k, j, cur + [T[j]])
            k -= 1; i = 0
    rec(total, min(mx, total), 0, [])
    return out
@lru_cache(None)
def taut(t):
    a = 1
    for s in set(t): c = t.count(s); a *= factorial(c) * taut(s) ** c
    return a
@lru_cache(None)
def comps(k):                                   # one cycle of trees with k points in total, up to rotation
    out = set()
    def rec(left, cur):
        if left == 0:
            c = tuple(cur); out.add(min(c[i:] + c[:i] for i in range(len(c)))); return
        for a in range(1, left + 1):
            for t in trees(a): rec(left - a, cur + [t])
    rec(k, []); return sorted(out)
def caut(c):
    a = sum(c[i:] + c[:i] == c for i in range(len(c)))
    for t in c: a *= taut(t)
    return a
res = []; tot = Fraction(0); num = 0
def allmaps(left, k, i, cur):
    global tot, num
    if left == 0:
        a = 1
        for c in set(cur): m = cur.count(c); a *= factorial(m) * caut(c) ** m
        tot += Fraction(1, a); num += 1
        if sum(len(c) == 1 for c in cur) % 3 == n * n % 3: res.append((a, cur))
        return
    while k > 0:
        if k <= left:
            C = comps(k)
            for j in range(i, len(C)): allmaps(left - k, k, j, cur + [C[j]])
        k -= 1; i = 0
allmaps(n, n, 0, [])
assert tot == Fraction(n ** n, factorial(n)), 'count check failed'
with open(f'rot{n}.txt', 'w') as f:
    for a, cur in res:
        d = [0] * n; nxt = [0]
        def put(t):
            me = nxt[0]; nxt[0] += 1
            for s in t: d[put(s)] = me
            return me
        for c in cur:
            roots = [put(t) for t in c]
            for i, r in enumerate(roots): d[r] = roots[(i + 1) % len(roots)]
        f.write(' '.join(map(str, d)) + '\n')
    f.write('-1\n')
print(f'n={n}: {num} maps up to renaming (check n^n/n! ok), {len(res)} with the right number of fixed points')
