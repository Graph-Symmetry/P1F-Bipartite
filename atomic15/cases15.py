# all cases of groups of order 6 and 9 for order 15 (README.md, "Groups"); writes grp/*.grp
from grplib import *
import os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
I=(0,1,2); idn=tuple(range(15))
def acts(orbs,G,k): # orbs: list of tuples of k small permutations -> k permutations of 15 points
    r=[[] for _ in range(k)]; b=0
    for o in orbs:
        for j in range(k): r[j]+=[b+x for x in o[j]]
        b+=len(o[0])
    assert b==15; return [tuple(x) for x in r]
# orbits of S3 = <a,b>, a^3 = b^2 = 1; of Z6 = <a,b>
R6=[(i,j) for j in range(2) for i in range(3)]; ix={x:i for i,x in enumerate(R6)}
S={1:((0,),(0,)),2:((0,1),(1,0)),3:((1,2,0),(0,2,1)),6:(tuple(ix[(i+1)%3,j] for i,j in R6),tuple(ix[-i%3,1-j] for i,j in R6))}
Z={1:S[1],2:S[2],6:(S[6][0],tuple(ix[i,1-j] for i,j in R6))}
A=tuple(3*(x//3)+(x+1)%3 for x in range(15)); Ai=tuple(A.index(x) for x in range(15)); inv=(0,)+tuple(((x-1)^1)+1 for x in range(1,15))
sixS=[[1]+[2]*7,[1]+[2]*4+[6],[1,2,6,6],[3]+[2]*6,[3]+[2]*3+[6],[3,6,6]]; sixZ=sixS[:3]
C={}
nm=lambda o:'_'.join(f'{x}x{o.count(x)}' for x in sorted(set(o)))
sw=lambda k:((1,0,2),idn,idn,k); tau=((1,2,0),idn,idn,idn)
for o in sixS:
    a,b=acts([S[x] for x in o],0,2); c,d=acts([S[x] for x in (3,6,6)],0,2)
    C['6A_S3_rows_'+nm(o)]=[(I,a,c,c),(I,b,d,d)]
    C['6B_S3_sym_'+nm(o)]=[(I,A,Ai,a),sw(b)]
for o in sixZ:
    a,b=acts([Z[x] for x in o],0,2); C['6B_Z6_sym_'+nm(o)]=[(I,A,A,a),sw(b)]
C['6C_Z6_rot']=[tau,(I,inv,inv,inv)]
C['6D_S3_rot_swap']=[tau,((1,0,2),inv,inv,inv)]
C['9F_Z9_rot']=[((1,2,0),idn,idn,A)]
C['9F_Z3xZ3_rot']=[tau,(I,A,A,A)]
chi=[(1,0),(0,1),(1,1),(1,2)]; R9=[(i,j) for i in range(3) for j in range(3)]; i9={x:i for i,x in enumerate(R9)}
reg=(tuple(i9[(i+1)%3,j] for i,j in R9),tuple(i9[i,(j+1)%3] for i,j in R9))
def role(l): # l: characters of the orbits of size 3; one regular orbit if there are only 2
    return acts([tuple(tuple((x+chi[c][g])%3 for x in range(3)) for g in range(2)) for c in l]+([reg] if len(l)==2 else []),0,2)
L=[]
for bs in ((2,2,2),(2,2,5),(2,5,5),(5,5,5)): L.append([[0]*bs[0],[1]*bs[1],[2]*bs[2]])
for r0 in ([0,1],[0]*4+[1],[0]*3+[1]*2):
    for bs in ((2,2),(2,5),(5,5)): L.append([r0,[2]*bs[0],[3]*bs[1]])
for l in L:
    q=[role(x) for x in l]; C['9E_Z3xZ3_'+'_'.join(''.join(map(str,x)) for x in l)]=[(I,q[0][g],q[1][g],q[2][g]) for g in range(2)]
if __name__=='__main__':
    os.makedirs('grp',exist_ok=True)
    for k,g in C.items(): assert write(f'grp/{k}.grp',g)==int(k[0]),k
    print(len(C),'cases')
