# test of atgrp: subgroups of the 8 known atomic squares of order 13; the complete search for each must find the square again
from grplib import *
import subprocess,itertools,random,time,sys,os,concurrent.futures as cf
os.chdir(os.path.dirname(os.path.abspath(__file__))); os.makedirs('test/grp',exist_ok=True)
rows=[]; sq={}
for l in open('../classes/K13_atomic_latin_squares.txt'):
    if l[0]=='#': rows=sq.setdefault(l.split()[0],[]) if len(l)>1 and l[1].isdigit() else rows
    elif l[0].isdigit() and len(l.split())==13: rows.append(list(map(int,l.split())))
assert len(sq)==8 and all(len(x)==13 for x in sq.values())
n=13; R=range(n)
def conj(L,p): # u[p[i]]=t[i]
    M=[[0]*n for _ in R]
    for r in R:
        for c in R:
            t=(r,c,L[r][c]); u=[0]*3
            for i in range(3): u[p[i]]=t[i]
            M[u[0]][u[1]]=u[2]
    return M
def norms(M): # all 13*12*13 labellings from the cycle of a row pair; yields (square, row map, col map, sym map)
    pos=[{s:c for c,s in enumerate(r)} for r in M]
    for a in R:
        for b in R:
            if a==b: continue
            cyc=[0]; 
            while len(cyc)<n: cyc.append(pos[a][M[b][cyc[-1]]])
            for s in R:
                C=cyc[s:]+cyc[:s]; sy={M[a][c]:i for i,c in enumerate(C)}; m=[None]*n; rm=[0]*n
                for r in R: row=tuple(sy[M[r][c]] for c in C); m[row[0]]=row; rm[r]=row[0]
                cm=[0]*n
                for i,c in enumerate(C): cm[c]=i
                yield tuple(m),tuple(rm),tuple(cm),tuple(sy[x] for x in R)
def canon(L): return min(x[0] for p in itertools.permutations(range(3)) for x in norms(conj(L,p)))
def group(L):
    b=next(norms(L)); inv=[{v:k for k,v in enumerate(b[i+1])} for i in range(3)]; G=[]
    for p in itertools.permutations(range(3)):
        for x in norms(conj(L,p)):
            if x[0]==b[0]: # t -> role change -> x maps -> inverse b maps
                G.append((p,)+tuple(tuple(inv[p[i]][x[1+p[i]][t]] for t in R) for i in range(3)))
    return G
def one(kg):
    k,L=kg; return k,group(L),canon(L)
if __name__=='__main__':
    with cf.ProcessPoolExecutor(6) as e: info={k:(G,c) for k,G,c in e.map(one,sq.items())}
    print({k:len(v[0]) for k,v in info.items()},flush=True)
    known={v[1]:k for k,v in info.items()}; jobs=[]; rnd=random.Random(1)
    for k,(G,c) in info.items():
        for g in rnd.sample(G,min(5,len(G))):
            assert all(sq[k][x[0]][x[1]]==x[2] for r in R for cc in R for x in [[ [g[1+g[0].index(i)][(r,cc,sq[k][r][cc])[g[0].index(i)]] for i in range(3)]][0]])
        types=set()
        def add(gens):
            S=closure(gens,40)
            if S and len(S) in (6,9,12,18):
                o=lambda g:next(i for i in range(1,99) if pw(g,i))
                t=(len(S),tuple(sorted((g[0],sum(x==i for q in g[1:] for i,x in enumerate(q))) for g in S)))
                if t not in types: types.add(t); jobs.append((k,len(S),gens))
        if len(G)>1:
            nt=[g for g in G if g!=((0,1,2),)+(tuple(R),)*3]; small=[g for g in nt if (closure([g],40) and len(closure([g],40))in(2,3,4,6,9))] if len(nt)<2500 else [g for g in rnd.sample(nt,3000) if (S:=closure([g],10)) and len(S) in (2,3,4,6,9)]
            for g in small[:400]: add([g])
            for _ in range(500): add([rnd.choice(small),rnd.choice(small)]) if small else 0
    print(len(jobs),'subgroups',flush=True)
    def classes(S):
        S=list(S); q=subprocess.run(['./canon.exe',str(n)],input='\n'.join(S)+'\n',stdout=subprocess.PIPE,text=True,creationflags=0x4000); o=q.stdout.split(); assert q.returncode==0 and len(o)==len(S),'canon stopped'; return o
    known2={classes([''.join(chr(65+x) for r in L for x in r)])[0]:k for k,L in sq.items()}; assert len(known2)==8
    def run(a):
        i,(k,o,gens)=a; f=f'test/grp/{i}'; write(f+'.grp',gens); t=time.time()
        try: r=subprocess.run(['./atgrp.exe',f+'.grp','search',f+'.txt'],stdout=subprocess.PIPE,text=True,creationflags=0x4000,timeout=float(sys.argv[1] if len(sys.argv)>1 else '200'))
        except subprocess.TimeoutExpired: return k,o,f'TIME LIMIT',len(open(f+'.txt').read().split('\n'))-1,None
        S=set(open(f+'.txt').read().split()); D=set(classes(S)); extra=''
        if o>6:
            write(f+'n.grp',gens,False); subprocess.run(['./atgrp.exe',f+'n.grp','search',f+'n.txt'],stdout=subprocess.DEVNULL,creationflags=0x4000,check=True); S2=set(open(f+'n.txt').read().split()); extra=f' | no shortcut {len(S2)}: '+('same classes' if set(classes(S2))==D else 'DIFFERENT CLASSES')
        return k,o,r.stdout.split('options')[1].strip()+extra,len(S),sorted(known2.get(d,'NEW') for d in D)
    t0=time.time()
    with cf.ThreadPoolExecutor(6) as e:
        for a in e.map(run,enumerate(jobs)): print(*a,'' if a[4] is None or a[0] in a[4] else '<<< OWN SQUARE MISSING',flush=True)
    print(round(time.time()-t0),'s')
