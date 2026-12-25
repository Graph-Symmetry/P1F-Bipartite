"""Case A3: remove each of the 14 points from each of the 23 perfect 1-factorisations of K(14) (K14_P1F.txt), keep the
atomic squares of order 13, and compare them with ../classes/K13_atomic_latin_squares.txt. Result: K13-13/k14."""
import os, subprocess
from itertools import combinations
os.chdir(os.path.dirname(os.path.abspath(__file__))); os.makedirs('K13-13/k14', exist_ok=True)
F = []
for l in open('K14_P1F.txt'):
    if l[0] == '#': F.append([])
    elif l[0] != '=': F[-1].append([int(v) for v in l.split()])
def cycles_ok(L, n):                                   # all pairs of lines differ by an n-cycle
    for a, b in combinations(L, 2):
        inv = [0] * n
        for x, y in enumerate(b): inv[y] = x
        x = t = 0
        while True:
            x = inv[a[x]]; t += 1
            if x == 0: break
        if t != n: return False
    return True
def degree1(R):                                        # check of the input: 13 factors, all edges, all unions 14-cycles
    P = []
    for w in R:
        m = [0] * 14
        for a, b in zip(w[::2], w[1::2]): m[a] = b; m[b] = a
        P.append(m)
    assert len({(x, m[x]) for m in P for x in range(14)}) == 14 * 13
    for a, b in combinations(P, 2):
        x = t = 0
        while True:
            x = b[a[x]]; t += 2
            if x == 0: break
        assert t == 14
    return P
n = 13; found = 0
with open('K13-13/k14/squares.txt', 'w') as out:
    for k, R in enumerate(F):
        P = degree1(R)
        for w in range(14):
            pt = [x for x in range(14) if x != w]; pos = {x: i for i, x in enumerate(pt)}
            S = [[pos[x if m[x] == w else m[x]] for x in pt] for m in P]
            C = [[S[r][x] for r in range(n)] for x in range(n)]; Y = [[0] * n for _ in range(n)]
            for r in range(n):
                for x in range(n): Y[S[r][x]][x] = r
            assert cycles_ok(S, n)
            if cycles_ok(C, n) and cycles_ok(Y, n):
                found += 1; out.write(f'#{found} factorisation {k + 1}, point {w} removed\n' + ''.join(' '.join(map(str, v)) + '\n' for v in S))
print(len(F), 'factorisations of K(14),', found, 'atomic squares. File 2 = the 8 known squares')
print(subprocess.run(['./atomic.exe', 'merge', '13', 'K13-13/k14/classes.txt', 'K13-13/k14/squares.txt', '../classes/K13_atomic_latin_squares.txt'], capture_output=True, text=True).stdout)
