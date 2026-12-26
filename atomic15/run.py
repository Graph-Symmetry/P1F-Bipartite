"""python run.py n p k P SD : complete search atomg in P parts (split at depth SD), THR processes (default 6, max 8), below normal.
Ctrl+C stops; started again it continues with the parts not finished. Results: res/n_p_k/"""
# k = 'types': program atomt (no fixed rows, block types)
import os,subprocess,sys,time
os.chdir(os.path.dirname(os.path.abspath(__file__)))
n,p,k,P,SD=sys.argv[1:6]; P=int(P); THR=max(1,min(8,int(os.environ.get('THR','6'))))
w=f'res/{n}_{p}_{k}_P{P}_SD{SD}'; os.makedirs(w,exist_ok=True)
todo=[j for j in range(P) if not os.path.exists(f'{w}/{j}.done')]; had=P-len(todo); tot=len(todo); fin=0; live={}; t0=time.time(); last=0
print(f'order {n}, p={p}, fixed rows {k}: {P} parts, {had} already finished, {THR} threads',flush=True)
try:
    while todo or live:
        while todo and len(live)<THR:
            j=todo.pop(0); live[j]=subprocess.Popen((['./atomt.exe',n,p] if k=='types' else ['./atomg.exe','auto',n,p,k])+['search',f'{w}/{j}.txt',str(j),str(P),SD],stdout=open(f'{w}/{j}.log','w'),creationflags=0x4000)
        for j in [j for j,q in live.items() if q.poll() is not None]:
            if live.pop(j).returncode: sys.exit(f'part {j} FAILED')
            t=open(f'{w}/{j}.log').read()
            if 'nodes' not in t or 'ERROR' in t: sys.exit(f'part {j} BAD LOG')
            if 'FOUND' in t: print(f'\n*** part {j}: '+t.split('\n')[0],flush=True)
            open(f'{w}/{j}.done','w').write('done'); fin+=1
            if time.time()-last>5 or not todo: last=time.time(); m=(last-t0)/60; print(f'\r{had+fin} of {P} parts, {m:.1f} min, about {m/fin*(tot-fin):.0f} min left   ',end='',flush=True)
        time.sleep(.05)
except KeyboardInterrupt: sys.exit('\nstopped, NOT complete. Start again to continue.')
finally:
    for q in live.values(): q.kill()
N=S=0
for j in range(P):
    l=[x for x in open(f'{w}/{j}.log') if x.startswith('n=')][0]; N+=int(l.split('nodes ')[1].split(',')[0]); S+=int(l.split('solutions ')[1].split(',')[0])
with open(f'{w}/all.txt','w') as f:
    for j in range(P): f.write(open(f'{w}/{j}.txt').read())
print(f'\nALL PARTS FINISHED: nodes {N}, solutions {S}')
print('NO atomic square found' if S==0 else f'ATOMIC SQUARES FOUND, see {w}/all.txt')
