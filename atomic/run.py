"""python run.py side|swap|rotate n    complete search for atomic Latin squares of order n
  side = with a symmetry of order 2 that keeps rows, columns and symbols (autotopism)
  swap = with a symmetry that exchanges columns and symbols and fixes one row (PAIRS)
  rotate = with a symmetry of order 3 that rotates rows, columns and symbols (ROT)
THR = threads (default 6, at most 8), low priority. Ctrl+C stops; when started again it continues with the parts not
finished. Results: K<n>-<n>/<case>/parts and classes.txt."""
import os, subprocess, sys, time
os.chdir(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists('atomic.exe'): sys.exit('atomic.exe is missing: run build.bat first')
case, n = sys.argv[1], int(sys.argv[2]); THR = max(1, min(8, int(os.environ.get('THR', '6'))))
P = {('side', 13): 295, ('swap', 13): 64, ('rotate', 13): 400}.get((case, n), 8)
w = f'K{n}-{n}/{case}/parts'; os.makedirs(w, exist_ok=True); LOW = 0x4000 if os.name == 'nt' else 0
env = {k: v for k, v in os.environ.items() if k not in ('PAIRS', 'ROT')}
if case == 'swap': env['PAIRS'] = '1'
if case == 'rotate':
    env['ROT'] = '1'
    if not os.path.exists(f'rot{n}.txt'): subprocess.run([sys.executable, 'diagonals.py', str(n)], check=True)
if case == 'side' and not os.path.exists(f'rows{n}.txt'): subprocess.run(['./atomic.exe', 'rows', str(n), 'x'], env=env, creationflags=LOW, check=True)
todo = [j for j in range(P) if not os.path.exists(f'{w}/{j}.done')]; had = P - len(todo); live = {}; t0 = time.time(); fin = 0; tot = len(todo)
print(f'order {n}, {case}: {P} parts, {had} already finished, {THR} threads', flush=True)
try:
    while todo or live:
        while todo and len(live) < THR:
            j = todo.pop(0); live[j] = subprocess.Popen(['./atomic.exe', 'search', str(n), f'{w}/{j}.txt', str(j), str(P)], env=env, stdout=open(f'{w}/{j}.log', 'w'), creationflags=LOW)
        for j in [j for j, q in live.items() if q.poll() is not None]:
            if live.pop(j).returncode: sys.exit(f'part {j} FAILED, see {w}/{j}.log')
            open(f'{w}/{j}.done', 'w').write('done'); fin += 1; m = (time.time() - t0) / 60
            print(f'\r{had + fin} of {P} parts, {m:.1f} min, about {m / fin * (tot - fin):.0f} min left   ', end='', flush=True)
        time.sleep(0.2)
except KeyboardInterrupt:
    sys.exit('\nstopped, NOT complete. Start again to continue.')
finally:
    for q in live.values(): q.kill()
print('\nALL PARTS FINISHED')
with open(f'{w}/all.txt', 'w') as f:
    for j in range(P): f.write(open(f'{w}/{j}.txt').read())
ref = {13: '../classes/K13_atomic_latin_squares.txt'}.get(n)
if ref: print('File 2 = the 8 known squares; a class found only in file 1 is NEW, only in file 2 = not in this case')
print(subprocess.run(['./atomic.exe', 'merge', str(n), f'K{n}-{n}/{case}/classes.txt', f'{w}/all.txt'] , capture_output=True, text=True).stdout)
if ref: print(subprocess.run(['./atomic.exe', 'merge', str(n), f'K{n}-{n}/{case}/compare.txt', f'{w}/all.txt', ref], capture_output=True, text=True).stdout)
