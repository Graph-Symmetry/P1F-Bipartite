"""Which atomic classes of a P1F list have the PAIRS symmetry (one row = identity, the others in inverse pairs)?
python check_pairs.py list.txt "#n #n ..."   independent of atomic.cpp"""
import sys
want = set(sys.argv[2].split()); cl = {}; k = ''
for l in open(sys.argv[1]):
    if l[0] == '#': k = l.split()[0]
    elif k in want: cl.setdefault(k, []).append([int(v) for v in l.split()])
for k, L in cl.items():
    n = len(L); T = []
    for r, l in enumerate(L):
        for a, b in zip(l[::2], l[1::2]):
            if a & 1: a, b = b, a
            T.append((r, a // 2, b // 2))
    res = []
    for p, q, s in ((0, 1, 2), (1, 0, 2), (2, 0, 1)):
        S = [[0] * n for _ in range(n)]
        for t in T: S[t[p]][t[q]] = t[s]
        for r0 in range(n):
            z = [0] * n
            for x in range(n): z[S[r0][x]] = x
            R = {tuple(z[y] for y in w) for w in S}
            inv = lambda w: tuple(sorted(range(n), key=lambda x: w[x]))
            if all(inv(w) in R for w in R):
                res.append(('all rows self-inverse' if all(inv(w) == w for w in R) else 'PAIRS'))
    print(k, {v: res.count(v) for v in set(res)})
