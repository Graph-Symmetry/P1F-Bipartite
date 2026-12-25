"""python check_rot.py file n : for each square (n lines of n symbols) counts the symmetries of order 3 that rotate rows, columns
and symbols. Direct computation, independent of atomic.cpp."""
import sys
n = int(sys.argv[2]); sq = []; cur = []
for l in open(sys.argv[1]):
    try: v = [int(x) for x in l.split()]
    except ValueError: cur = []; continue
    if len(v) == n:
        cur.append(v)
        if len(cur) == n: sq.append(cur); cur = []
for k, S in enumerate(sq):
    # M = rotated square: (r,x,y) in S -> row x, column y, symbol r. Isotopisms t: S -> M, then sigma = back-rotation o t
    M = [[0] * n for _ in range(n)]
    for r in range(n):
        for x in range(n): M[x][S[r][x]] = r
    Mi = [[0] * n for _ in range(n)]; Si = [[0] * n for _ in range(n)]
    for r in range(n):
        for x in range(n): Mi[r][M[r][x]] = x; Si[r][S[r][x]] = x
    order = []; x = 0
    for _ in range(n): order.append(x); x = Si[1][S[0][x]]
    good = other = 0; T = {(r, x, S[r][x]) for r in range(n) for x in range(n)}
    for i in range(n):
        for j in range(n):
            if i == j: continue
            for s in range(n):
                a = [0] * n; b = [0] * n; z = s                # a = map of columns, b = map of symbols
                for q in order: a[q] = z; b[S[0][q]] = M[i][z]; z = Mi[j][M[i][z]]
                c = [0] * n; ok = True; bi = [0] * n           # c = map of rows, from column 0
                pos = {M[r][a[0]]: r for r in range(n)}
                for r in range(n): c[r] = pos[b[S[r][0]]]
                for r in range(n):
                    if any(M[c[r]][a[x]] != b[S[r][x]] for x in range(n)): ok = False; break
                if not ok: continue
                # (r,x,y) -> triple (c r, a x, b y) of M = (x', y', r') of S
                sg = lambda t: (b[t[2]], c[t[0]], a[t[1]])
                assert all(sg(t) in T for t in T)
                if all(sg(sg(sg(t))) == t for t in T): good += 1
                else: other += 1
    print(f'square {k + 1}: {good} rotations of order 3, {other} rotating symmetries of higher order')
