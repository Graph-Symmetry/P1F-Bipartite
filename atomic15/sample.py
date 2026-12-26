# 8 minutes of random parts of the search tree for each big case of order 3 and 2; squares found are saved in test/
import subprocess,sys,os
os.chdir(os.path.dirname(os.path.abspath(__file__))); os.makedirs('test',exist_ok=True); sec=sys.argv[1] if len(sys.argv)>1 else '480'
L=[('3_autotopism_fixed0',28),('3_autotopism_fixed3',28),('3_rotation',32),('2_autotopism',58),('2_exchange',60)]
P=[subprocess.Popen(['./atgrp.exe',f'grp_prime/{k}.grp','est',str(d),sec,'2026',f'test/sample_{k}.txt'],stdout=subprocess.PIPE,text=True,creationflags=0x4000) for k,d in L]
try:
    for (k,d),p in zip(L,P):
        try: print(p.communicate(timeout=float(sec)+240)[0].strip(),'| squares saved:',os.path.getsize(f'test/sample_{k}.txt')//226,flush=True)
        except subprocess.TimeoutExpired: print(k,'stopped: one part too long; squares saved:',os.path.getsize(f'test/sample_{k}.txt')//226,flush=True)
finally:
    for p in P: p.kill()
