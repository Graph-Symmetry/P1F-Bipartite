"""Runs one case of the search, checks the result against the lists in ../classes. Started by the .bat files.

  python run.py subset<k> <n>           search number k for K(n,n); see SUBSETS below and K<n>-<n>/result/README.md
  python run.py estimate <n> <minutes>  sampling estimate of the number of classes with |Aut| = 2

THR = number of threads (default 6, at most 8). The processes run at low priority. Stop with Ctrl+C; when started
again, a run continues: finished parts are never repeated. The classes go to result/subset<k>/classes.txt, the working files to
result/subset<k>/parts.
"""
import glob, math, os, re, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, '..', 'src')
EXE, CYC = os.path.join(SRC, 'p1f_bip.exe'), os.path.join(SRC, 'cyclic_p1f.exe')
THR = max(1, min(8, int(os.environ.get('THR', '6'))))
LOW = 0x4000 if os.name == 'nt' else 0                     # BELOW_NORMAL_PRIORITY_CLASS
CASES = {'order2': {'P1F_K': '2'}, 'order3': {'P1F_K': '3'}, 'order4': {'P1F_K': '4'}, 'four': {'P1F_V4': '1'}}
SUBSETS = {11: ['order2', 'swap', 'cyclic'], 13: ['order3', 'order4', 'four', 'swap', 'cyclic']}
LISTS = {11: 'K11_11_P1F_aut_gt1.txt', 13: 'K13_13_P1F_aut_gt2.txt'}
# (case, n): number of parts, number of classes
KNOWN = {('order2', 11): (96, 2543), ('swap', 11): (1, 4), ('cyclic', 11): (1, 5),
         ('order3', 13): (1104, 20448), ('order4', 13): (12, 1182), ('four', 13): (4, 183),
         ('swap', 13): (1, 3916), ('cyclic', 13): (1, 9)}


def run_all(jobs, done):
    """jobs: (command, extra environment, log file). At most THR at a time; done(i) after each one."""
    todo, live = list(enumerate(jobs)), {}
    try:
        while todo or live:
            while todo and len(live) < THR:
                i, (cmd, env, log) = todo.pop(0)
                live[i] = subprocess.Popen(cmd, env=dict(os.environ, **env), stdout=open(log, 'w'),
                                           stderr=subprocess.DEVNULL, creationflags=LOW)
            for i in [i for i, p in live.items() if p.poll() is not None]:
                if live.pop(i).returncode:
                    sys.exit('FAILED, see ' + jobs[i][2])
                done(i)
            time.sleep(0.2)
    except KeyboardInterrupt:
        sys.exit('stopped, NOT complete. Start again to continue.')
    finally:
        for p in live.values():
            p.kill()


def merge(n, out, files):
    t = subprocess.run([EXE, 'merge', str(n), out] + files, capture_output=True, text=True)
    if t.returncode or 'NOT PERFECT' in t.stdout:
        sys.exit('merge failed:\n' + t.stdout)
    return int(re.search(r'merged: (\d+) classes', t.stdout).group(1))


def case(subset, n):
    name = SUBSETS[n][int(subset[6:]) - 1]; parts, want = KNOWN[name, n]
    res = f'result/{subset}/classes.txt'; w = f'result/{subset}/parts'; os.makedirs(w, exist_ok=True); t0 = time.time()
    left = [j for j in range(parts) if not os.path.exists(f'{w}/{j}.done')]
    print(f'K({n},{n}) {subset} ({name}): {parts} part(s), {parts - len(left)} already finished, {THR} threads', flush=True)
    jobs = []
    for j in left:
        out, log = f'{w}/{j}.txt', f'{w}/{j}.log'
        if name == 'cyclic':
            jobs.append(([CYC, str(n), out], {}, log))
        elif name == 'swap':
            jobs.append(([EXE, 'swap', str(n), out], {}, log))
        else:
            jobs.append(([EXE, 'search', str(n), out], dict(CASES[name], P1F_FULLSYM='1', P1F_SLICE=f'{j}/{parts}'), log))
    count = [parts - len(left)]

    def done(i):
        open(f'{w}/{left[i]}.done', 'w').write('done\n'); count[0] += 1
        print(f'\r{count[0]} of {parts} parts, {(time.time() - t0) / 60:.1f} min', end='', flush=True)
    run_all(jobs, done)
    with open(f'{w}/all.txt', 'w') as f:
        for j in range(parts):
            f.write(open(f'{w}/{j}.txt').read())
    got = merge(n, res, [f'{w}/all.txt'])
    ref = os.path.join(HERE, '..', 'classes', LISTS[n])
    size = merge(n, f'{w}/check.txt', [ref])
    new = merge(n, f'{w}/check.txt', [ref, res]) - size
    ok = got == want and new == 0
    print(f'\nK({n},{n}) {subset} ({name}): {got} classes (expected {want}), {new} not in {LISTS[n]}: ' + ('OK' if ok else 'DIFFERENT'))
    return 0 if ok else 1


def estimate(n, minutes):
    w = 'result/estimate'; os.makedirs(w, exist_ok=True)
    depth = {11: 12, 13: 20}[n]; sec = min(900, minutes * 60)
    have = [int(re.search(r's(\d+)\.txt', f).group(1)) for f in glob.glob(w + '/s*.txt') if 'weightedNodes' in open(f).read()]
    first = max(have, default=20000) + 1; k = THR * max(1, round(minutes * 60 / sec))
    print(f'K({n},{n}) estimate: {k} parts of {sec / 60:g} min, {THR} threads', flush=True)
    seeds = range(first, first + k)
    run_all([([EXE, 'search', str(n), f'{w}/s{s}.txt'], {'P1F_K': '2', 'P1F_EST': str(depth), 'P1F_SEC': str(sec),
              'P1F_SEED': str(s)}, f'{w}/log.txt') for s in seeds], lambda i: None)
    T = a = a2 = b = steps = 0; hits = []
    for f in glob.glob(w + '/s*.txt'):
        L = open(f).read().split('\n')
        if len(L) < 2 or 'weightedNodes' not in L[-2]:
            continue
        q = L[-2].split(); T += int(q[1]); a += float(q[3]); a2 += float(q[5]); b += float(q[7]); steps += int(q[13])
        h = [l.split()[0] for l in L[:-2] if l]
        if h:
            hits.append((re.search(r's(\d+)\.txt', f).group(1), h))
    m = (n - 1) // 2; C = 2 ** m * math.factorial(m); mu = a / T; se = math.sqrt(max(0, a2 / T - mu * mu) / T)
    k = sum(len(h) for _, h in hits)
    print(f'{T} samples, {steps:.3g} steps, {k} samples with solutions')
    if not k:
        print('no solution found yet: run it longer'); return 0
    print(f'classes with |Aut| = 2 and an involution that keeps the sides: about {b / T / C:.3g}, standard error {se / C:.2g}')
    with open(w + '/examples_all.txt', 'w') as f:            # repeat the samples with solutions and save them
        for s, h in hits:
            subprocess.run([EXE, 'search', str(n), w + '/one.txt'], stdout=subprocess.DEVNULL, creationflags=LOW, check=True,
                           env=dict(os.environ, P1F_K='2', P1F_EST=str(depth), P1F_SEED=s, P1F_REPLAY=' '.join(h)))
            f.write(open(w + '/one.txt').read())
    print(merge(n, w + '/examples.txt', [w + '/examples_all.txt']), 'different classes saved in', w + '/examples.txt')
    return 0


if __name__ == '__main__':
    if not os.path.exists(EXE) or not os.path.exists(CYC):
        sys.exit('src\\p1f_bip.exe or src\\cyclic_p1f.exe is missing: run build.bat first')
    if sys.argv[1] == 'estimate':
        sys.exit(estimate(int(sys.argv[2]), float(sys.argv[3])))
    sys.exit(case(sys.argv[1], int(sys.argv[2])))
