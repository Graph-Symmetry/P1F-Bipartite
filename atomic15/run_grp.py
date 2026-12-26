"""python run_grp.py : complete searches atgrp for all grp/*.grp, big cases in parts; THR processes (default 6, max 8), below normal.
Ctrl+C stops; started again it continues with the parts not finished. Results: res/groups/"""
import glob,os,re,subprocess,sys,time
os.chdir(os.path.dirname(os.path.abspath(__file__))); THR=max(1,min(8,int(os.environ.get('THR','6')))); w=os.environ.get('OUT','res/groups'); os.makedirs(w,exist_ok=True)
BIG={'6D_S3_rot_swap':(2000,20),'6B_Z6_sym_1x1_2x1_6x2':(200,13),'6C_Z6_rot':(200,10),'6A_S3_rows_1x1_2x1_6x2':(40,12),'6A_S3_rows_3x1_6x2':(40,12)}
case=sorted((os.path.basename(f)[:-4] for f in glob.glob('grp/*.grp')),key=lambda k:BIG.get(k,(1,0))[0]); assert len(case)==32
J=[(k,j) for k in case for j in range(BIG.get(k,(1,0))[0])]
nm=lambda a:f'{w}/{a[0]}.{a[1]}'
todo=[a for a in J if not os.path.exists(nm(a)+'.done')]; had=len(J)-len(todo); tot=len(todo); fin=0; live={}; t0=time.time(); last=0
print(f'order 15, groups of order 6 and 9: 32 cases, {len(J)} parts, {had} already finished, {THR} threads',flush=True)
try:
    while todo or live:
        while todo and len(live)<THR:
            a=todo.pop(0); P,SD=BIG.get(a[0],(1,0))
            live[a]=subprocess.Popen(['./atgrp.exe',f'grp/{a[0]}.grp','search',nm(a)+'.txt',str(a[1]),str(P),str(SD)],stdout=open(nm(a)+'.log','w'),creationflags=0x4000)
        for a in [a for a,q in live.items() if q.poll() is not None]:
            if live.pop(a).returncode: sys.exit(f'{nm(a)} FAILED')
            if not re.search(r'nodes \d+, solutions \d+',open(nm(a)+'.log').read()): sys.exit(f'{nm(a)} BAD LOG')
            if os.path.getsize(nm(a)+'.txt'): print(f'\n*** ATOMIC SQUARE FOUND, see {nm(a)}.txt',flush=True)
            open(nm(a)+'.done','w').write('done'); fin+=1
            if time.time()-last>5 or not todo: last=time.time(); m=(last-t0)/60; print(f'\r{had+fin} of {len(J)} parts, {m:.1f} min, about {m/fin*(tot-fin):.0f} min left   ',end='',flush=True)
        time.sleep(.05)
except KeyboardInterrupt: sys.exit('\nstopped, NOT complete. Start again to continue.')
finally:
    for q in live.values(): q.kill()
S=N=0; print()
with open(f'{w}/summary.txt','w') as f:
    for k in case:
        n=s=0
        for j in range(BIG.get(k,(1,0))[0]): m=re.search(r'nodes (\d+), solutions (\d+)',open(nm((k,j))+'.log').read()); n+=int(m[1]); s+=int(m[2])
        f.write(f'{k}: nodes {n}, solutions {s}\n'); N+=n; S+=s
print(f'ALL PARTS FINISHED: 32 cases, nodes {N}, solutions {S}')
print('NO atomic square found' if S==0 else f'ATOMIC SQUARES FOUND, see {w}/*.txt')
