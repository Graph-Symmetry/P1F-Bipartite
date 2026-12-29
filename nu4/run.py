"""python run.py 13   complete search: Latin squares of order n with nu >= 4 and an autotopism of order 2
THR = threads (default 8, at most 8), low priority. Ctrl+C stops; started again it continues with the parts not finished.
Results: K<n>-<n>/parts, K<n>-<n>/classes.txt (every main class once)."""
import os, subprocess, sys, time
os.chdir(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists('nu4.exe'): sys.exit('nu4.exe is missing: run build.bat first')
n = int(sys.argv[1]); THR = max(1, min(8, int(os.environ.get('THR', '8')))); P = {13: 658}.get(n, 8)
w = f'K{n}-{n}/parts'; os.makedirs(w, exist_ok=True); LOW = 0x4000
known = {13: 7, 11: 7}[n]
todo = [j for j in range(P) if not os.path.exists(f'{w}/{j}.done')]; had = P - len(todo); live = {}; t0 = time.time(); fin = 0; tot = len(todo); sq = 0
print(f'order {n}: {P} parts, {had} already finished, {THR} threads', flush=True)
try:
    while todo or live:
        while todo and len(live) < THR:
            j = todo.pop(0); live[j] = subprocess.Popen(['./nu4.exe', 'fast', str(n), f'{w}/{j}.txt', str(j), str(P)], stdout=open(f'{w}/{j}.log', 'w'), creationflags=LOW)
        for j in [j for j, q in live.items() if q.poll() is not None]:
            if live.pop(j).returncode or 'first rows' not in open(f'{w}/{j}.log').read(): sys.exit(f'part {j} FAILED, see {w}/{j}.log')
            open(f'{w}/{j}.done', 'w').write('done'); fin += 1; m = (time.time() - t0) / 60; sq += open(f'{w}/{j}.txt').read().count('#')
            print(f'\r{had + fin} of {P} parts, {m:.1f} min, about {m / fin * (tot - fin):.0f} min left, squares found now: {sq}   ', end='', flush=True)
        time.sleep(0.2)
except KeyboardInterrupt:
    sys.exit('\nstopped, NOT complete. Start again to continue.')
finally:
    for q in live.values(): q.kill()
print('\nALL PARTS FINISHED')
with open(f'{w}/all.txt', 'w') as f:
    for j in range(P): f.write(open(f'{w}/{j}.txt').read())
print(subprocess.run(['./nu4.exe', 'merge', str(n), f'K{n}-{n}/classes.txt', f'{w}/all.txt'], capture_output=True, text=True).stdout)
print(f'Expected: {known} main classes. |Aut| = 0 means that this 1-factorisation is not perfect: nu = 4.')
