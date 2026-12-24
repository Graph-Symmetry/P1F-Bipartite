"""Independent check of the lists in ../classes. Python 3 only; shares nothing with the search program.

  python verify.py                 all lists
  python verify.py <file> [step]   one list; with step, only every step-th class (a quick look)

For every class: 1. each line is a 1-factor of K(n,n) (sides = even and odd vertices); 2. the n factors share no edge;
3. the union of every two factors is one cycle of length 2n; 4. the automorphisms are counted and compared with the |Aut|
in the file. For the whole list: 5. no two classes are isomorphic (an invariant first, then a direct test when two
classes have the same invariant). It does not check that the list is complete; see METHOD.md for that.
THR = number of processes (default 6, at most 8).
"""
import glob, os, re, sys, time
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))


def read(path):
    out = []
    for line in open(path):
        if line.startswith('#'):
            out.append((int(re.search(r'\|Aut\| = (\d+)', line).group(1)), []))
        elif line.strip() and not line.startswith('='):
            out[-1][1].append([int(x) for x in line.split()])
    return out


def colours(F):
    C = [[-1] * len(F[0]) for _ in F[0]]
    for i, f in enumerate(F):
        for u, v in enumerate(f):
            C[u][v] = i
    return C


def extend(F, G, CF, CG, g, p, v, w):
    """Adds v -> w and all that follows to g (vertices) and p (factors). False = impossible."""
    used, pinv, todo = {x: u for u, x in g.items()}, {j: i for i, j in p.items()}, [(v, w)]
    while todo:
        v, w = todo.pop()
        if v in g or w in used:
            if g.get(v) != w:
                return False
            continue
        fresh = []
        for u, x in g.items():
            i, j = CF[u][v], CG[x][w]
            if (i < 0) != (j < 0):
                return False
            if i < 0:
                continue
            if i in p or j in pinv:
                if p.get(i) != j:
                    return False
            else:
                p[i] = j; pinv[j] = i; fresh.append(i)
        g[v] = w; used[w] = v
        todo += [(F[i][v], G[j][w]) for i, j in p.items()]
        for i in fresh:
            todo += [(F[i][u], G[p[i]][x]) for u, x in g.items()]
    return True


def count_maps(F, G):
    """Number of isomorphisms from F to G."""
    V, CF, CG = len(F[0]), colours(F), colours(G)

    def go(g, p):
        if len(g) == V:
            return 1
        v = min(set(range(V)) - set(g)); total = 0
        for w in set(range(V)) - set(g.values()):
            a, b = dict(g), dict(p)
            if extend(F, G, CF, CG, a, b, v, w):
                total += go(a, b)
        return total
    return go({}, {})


def check(item):
    """Checks 1-4 for one class. Returns (error or None, invariant)."""
    aut, lines = item
    n = len(lines); V = 2 * n; F, edges = [], set()
    for l in lines:
        if sorted(l) != list(range(V)) or any((u + v) % 2 == 0 for u, v in zip(l[::2], l[1::2])):
            return 'not a 1-factor', None
        m = [0] * V
        for u, v in zip(l[::2], l[1::2]):
            m[u], m[v] = v, u; edges.add((min(u, v), max(u, v)))
        F.append(m)
    if len(edges) != n * n:
        return 'factors share an edge', None
    inv = []
    for i in range(n):
        for j in range(i):
            pos, v, t = {}, 0, 0
            while v not in pos:
                pos[v] = t; v = F[i][v]; pos[v] = t + 1; v = F[j][v]; t += 2
            if t != V or v != 0:
                return 'two factors do not form one cycle', None
            part = []                                 # how long the edges of the other factors are on this cycle
            for k in range(n):
                if k != i and k != j:
                    part.append(tuple(sorted(min((pos[u] - pos[F[k][u]]) % V, (pos[F[k][u]] - pos[u]) % V) for u in range(0, V, 2))))
            inv.append(tuple(sorted(part)))
    a = count_maps(F, F)
    if a != aut:
        return f'wrong |Aut|: file {aut}, computed {a}', None
    return None, hash(tuple(sorted(inv)))             # hashes of numbers are the same in every process


def partner(lines):
    F = []
    for l in lines:
        m = [0] * len(l)
        for u, v in zip(l[::2], l[1::2]):
            m[u], m[v] = v, u
        F.append(m)
    return F


def main():
    one = sys.argv[1:2]; step = int(sys.argv[2]) if len(sys.argv) > 2 else 1; bad = 0
    for path in one or sorted(glob.glob(os.path.join(HERE, '..', 'classes', '*.txt'))):
        t = time.time(); data = read(path)[::step]; groups = {}; errors = tests = 0
        with Pool(max(1, min(8, int(os.environ.get('THR', '6'))))) as P:
            for k, (err, inv) in enumerate(P.imap(check, data, 20)):
                if err:
                    print(f'  class {k * step + 1}: {err}'); errors += 1
                else:
                    groups.setdefault(inv, []).append(k)
        for g in groups.values():
            for x in range(len(g)):
                for y in range(x):
                    tests += 1
                    if count_maps(partner(data[g[y]][1]), partner(data[g[x]][1])):
                        print(f'  classes {g[y] * step + 1} and {g[x] * step + 1} are isomorphic'); errors += 1
        dist = {}
        for a, _ in data:
            dist[a] = dist.get(a, 0) + 1
        print(f'{"ERROR" if errors or not data else "OK":5s} {os.path.basename(path)}: {len(data)} classes, {errors} errors, '
              f'{tests} direct isomorphism tests, {time.time() - t:.0f} s')
        print('      |Aut|: ' + ', '.join(f'{a}: {c}' for a, c in sorted(dist.items())), flush=True)
        bad += errors + (not data)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
