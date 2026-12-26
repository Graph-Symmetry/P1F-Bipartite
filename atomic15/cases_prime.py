# order 15: groups of prime order 7, 5 (with fixed rows), 3 and 2 for atomic squares (grp_prime/): atgrp grp_prime/x.grp search out.txt, or est 99 60 1
from grplib import *
import os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
I=(0,1,2); i15=tuple(range(15))
def a(p,k): return tuple(range(k))+tuple(k+(x//p)*p+(x+1)%p for x in range(15-k)) # k fixed points, cycles of length p
if __name__=='__main__':
    os.makedirs('grp_prime',exist_ok=True)
    for k in (0,3,6,9,12,15): write(f'grp_prime/3_autotopism_fixed{k}.grp',[(I,a(3,k),a(3,0),a(3,0))])
    write('grp_prime/3_rotation.grp',[((1,2,0),i15,i15,i15)])
    for k in (5,10,15): write(f'grp_prime/5_fixed{k}.grp',[(I,a(5,k),a(5,0),a(5,0))])
    write('grp_prime/7.grp',[(I,a(7,1),a(7,1),a(7,1))])
    write('grp_prime/2_autotopism.grp',[(I,a(2,1),a(2,1),a(2,1))]); write('grp_prime/2_exchange.grp',[((1,0,2),i15,i15,a(2,1))])
