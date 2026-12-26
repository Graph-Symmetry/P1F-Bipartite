# groups of autoparatopisms: element = (p,q0,q1,q2), triple t -> u, u[p[i]] = q_i[t[i]]
def mul(g,h): # first h, then g
    p=tuple(g[0][h[0][i]] for i in range(3)); return (p,)+tuple(tuple(g[1+h[0][i]][x] for x in h[1+i]) for i in range(3))
def closure(gens,lim=20000):
    n=len(gens[0][1]); e=((0,1,2),)+(tuple(range(n)),)*3; S={e}; q=[e]
    for x in q:
        for g in gens:
            y=mul(g,x)
            if y not in S:
                S.add(y); q.append(y)
                if len(S)>lim: return None
    return S
def permcent(K,n): # generators of the centraliser in Sym(n) of the permutation group K (all its elements)
    orbs=[]; seen=set()
    for x in range(n):
        if x not in seen: o={g[x] for g in K}; seen|=o; orbs.append((x,o))
    def m(p,q):
        d={}
        for g in K:
            if d.setdefault(g[p],g[q])!=g[q]: return None
        return d if len(set(d.values()))==len(d) else None
    out=[]
    for i,(p,o) in enumerate(orbs):
        for q in sorted(o):
            d=m(p,q)
            if d and q!=p: out.append(tuple(d.get(x,x) for x in range(n)))
        for p2,o2 in orbs[i+1:]:
            if len(o2)!=len(o): continue
            for q in sorted(o2):
                d=m(p,q)
                if d: e={v:k for k,v in d.items()}; out.append(tuple(d.get(x,e.get(x,x)) for x in range(n))); break
    return out
def cent(S):
    n=len(next(iter(S))[1]); out=[]; done=set(); idn=tuple(range(n))
    for i in range(3):
        if i in done: continue
        to={}
        for g in sorted(S): to.setdefault(g[0][i],g[1+i])
        done|=set(to)
        for x in permcent({g[1+i] for g in S if g[0][i]==i},n):
            q=[idn]*3
            for j,a in to.items():
                inv=[0]*n
                for k,v in enumerate(a): inv[v]=k
                q[j]=tuple(a[x[inv[y]]] for y in range(n))
            out.append(((0,1,2),)+tuple(q))
    return out
def write(fn,gens,withcent=True):
    S=closure(gens); c=cent(S) if withcent else []; f=lambda g:' '.join(map(str,g[0]))+'\n'+'\n'.join(' '.join(map(str,q)) for q in g[1:])+'\n'
    for x in c:
        for g in gens: assert mul(x,g)==mul(g,x)
    open(fn,'w').write(f'{len(gens[0][1])}\n{len(gens)}\n'+''.join(map(f,gens))+f'{len(c)}\n'+''.join(map(f,c))); return len(S)
