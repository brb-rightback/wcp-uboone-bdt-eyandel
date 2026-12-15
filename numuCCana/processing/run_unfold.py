#!/usr/bin/env python3
# The cross-section (unfolding) configurations of numuCCana up to the CV and the systematics, as run_validation.py does for
# the validation configurations (same work-directory layout, state, local / grid running, --status / --reset / --dry-run /
# --breakdown / --save; most of it reused from run_validation.py), but with the response-only (xs) chain and without TLee:
# the unfolding and its covariance (TLee) are done afterwards, separately, from these outputs.
#
#   numuCCana/unfolding/<config with / as _>/      (as run_validation.py: configurations/, config.txt, bin, logs/, ...)
#
# Tasks of a configuration (run from its work directory):
#   conv:<n>      ./bin/convert_checkout_hist_xs <cv_input file> <its hist file>   one per cv_input.txt row (reco + signal + R)
#   merge         ./bin/merge_hist -r0 -l0 -e2 (-> mcstat/0.log, MC statistics) and -e1 (-> merge.root, the spectra TLee reads)
#   merge_xs      ./bin/merge_hist_xs -r0 -e2 (-> mcstat/xs_tot.log, MC statistics of the xs channels, as merge) and -e1
#                 (-> merge_xs.root: data, CV prediction, mat_R, vec_signal)
#   stat_data, stat_pred   as run_validation.py, for configurations with "val" in the name
#   xs:17         ./bin/xs_cov_matrix -r17 -h1 -u1               -> hist_rootfiles/XsFlux/cov_xs.root (GENIE XS, response only)
#                 (-u1, every xs_cov_matrix task: each universe also saved, XsVars1.root, rwVars_<name>_1.root, rwcorVars_<name>_1.root,
#                 gen<N>Vars1.root in the work directory, for the blockwise covariance of run_blockwise.py)
#   xf:<N>        ./bin/xf_cov_matrix -r<N> -h1                  -> hist_rootfiles/XsFlux/cov_<N>.root, for the flux / reinteraction
#                 files TLee will read: N = 1 ... 16, or those of the "XsFlux" row of TLee_config.txt, without the ones a "Cov"
#                 row replaces (cov_xs.root for 17)
#   rwxs:<name>:<N>  ./bin/xs_cov_matrix -r<N> -wconfigurations/<file> -t<name> -h1 -> XsFlux/cov_rw_<name>.root (N = 18),
#                 cov_rw_cor_<name>.root (19): each data-driven reweighting systematic of rw_sys_list.txt, response only
#   genxs:<N>     ./bin/xs_cov_matrix -r<N> -h1                  -> XsFlux/cov_xs_<N>.root: each generator unisim of
#                 gen_sys_input.txt (#period N >= 20), response only
#   det:<N>       as run_validation.py (det_input.txt; not with --no-det)
# CV-only configurations (the last folder "truth", e.g. configurations/fakedata/<gen>/<meas>/truth, or --cv-only): conv and
# merge_xs only (the true signal of a sample, vec_signal of merge_xs.root).
#
# Local (SL7 container with uboonecode set up):
#   python3 numuCCana/processing/run_unfold.py --base fakedata --configs nuwro/KEmuon_1d/unfold,nuwro/KEmuon_1d/truth -j 6
# Grid: --grid --app-dir <build> [--wait] (inputs read over xrootd from their /pnfs copies, as run_validation.py).
# --status, --reset <regex>, --dry-run as run_validation.py; --summary rewrites <work dir>/summary.txt (the state of every task
# and the outputs of each configuration); --save copies each configuration whose tasks are all done to
# <save dir>/hist_rootfiles_<config.txt>_<N> (merge*.root, hist_rootfiles/, mcstat/, configuration/, logs/).
# --breakdown: the plot_hist breakdown plots as run_validation.py, with the statistical errors (default "-r0 -e1": no TLee here).
import argparse, fcntl, hashlib, os, re, shutil, signal, socket, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_validation as V
import run_production as rp
from run_production import State, log
import grid as G

ANA = V.ANA
CONF = V.CONF
V.GRID_RES.setdefault('xs', ('8GB', '12h'))             # xs_cov_matrix: the response histograms of every universe
V.scratch = lambda config, *p: G.scratch_dir('unfolding', config.replace('/', '_'), *p)   # not the validation scratch area


def config_files(base, config):
    '''{file name: text} of a configuration, as run_validation.config_files (every level's *.txt), without needing TLee_config.txt'''
    out = {}
    d = os.path.join(CONF, base)
    for level in [''] + config.split('/'):
        d = os.path.join(d, level) if level else d
        if not os.path.isdir(d):
            raise rp.StepError('no configuration folder %s' % d)
        for f in sorted(os.listdir(d)):
            if f.endswith('.txt') and os.path.isfile(os.path.join(d, f)):
                out[f] = open(os.path.join(d, f)).read()
    for need in ('cov_input.txt', 'cv_input.txt', 'xs_ch.txt', 'xs_real_bin.txt'):
        if need not in out:
            raise rp.StepError('%s/%s: no %s (not a cross-section configuration)' % (base, config, need))
    return out


def tlee_flux_files(text):
    '''(files TLee reads: the "XsFlux" list or None for all, {index replaced by a "Cov" row}) from TLee_config.txt'''
    sel, repl = None, set()
    for l in text.split('\n'):
        t = l.split('#')[0].split()
        if len(t) == 2 and t[0] == 'XsFlux':
            sel = set()
            for tok in t[1].split(','):
                lo, _, hi = tok.partition('-')
                sel.update(range(int(lo), int(hi or lo) + 1))
        if len(t) == 6 and t[0] == 'Cov' and t[1] == '1' and t[4].isdigit() and int(t[4]) > 0:
            repl.add(int(t[4]))
    return sel, repl


def build_tasks(config, a):
    files = config_files(a.base, config)
    tasks = []
    add = lambda **kw: tasks.append(kw)
    where = '%s/%s' % (a.base, config)
    cv_only = a.cv_only or config.rstrip('/').split('/')[-1] == 'truth'
    convs = []
    for i, t in enumerate(V.table(files['cv_input.txt'])):
        n = 'conv:%02d' % i
        add(name=n, kind='conv', cmd=['./bin/convert_checkout_hist_xs', t[3], t[4]], out=os.path.normpath(t[4]), deps=[], file=t[3])
        convs.append(n)
    add(name='merge_xs', kind='merge', cmd=['bash', '-c', './bin/merge_hist_xs -r0 -e2 && ./bin/merge_hist_xs -r0 -e1 1>&2'],
        out='merge_xs.root', deps=list(convs), log_to='mcstat/xs_tot.log')
    if not cv_only:
        add(name='merge', kind='merge', cmd=['bash', '-c', './bin/merge_hist -r0 -l0 -e2 && ./bin/merge_hist -r0 -l0 -e1 1>&2'],
            out='merge.root', deps=list(convs), log_to='mcstat/0.log')
        if 'val' in config:
            add(name='stat_data', kind='stat', cmd=['./bin/stat_cov_matrix', '-r0', '-h1', '-s%d' % V.DET_SEED], out='hist_rootfiles/run_data_stat.root',
                final='mcstat/run_data_stat.root', deps=[])
            add(name='stat_pred', kind='stat', cmd=['./bin/stat_pred_cov_matrix', '-r0', '-h1', '-s%d' % V.DET_SEED], out='hist_rootfiles/run_pred_stat.root',
                final='mcstat/run_pred_stat.root', deps=[])
        sel, repl = tlee_flux_files(files.get('TLee_config.txt', ''))
        if 'xf_input.txt' in files:
            add(name='xs:17', kind='xs', cmd=['./bin/xs_cov_matrix', '-r17', '-h1', '-u1'], out='hist_rootfiles/XsFlux/cov_xs.root', deps=[])
            # the total-rate files TLee will read: 1 ... 16 (17 is the GENIE XS knobs: cov_xs.root, response only), or the
            # "XsFlux" list of TLee_config.txt, without those a "Cov" row replaces
            runs = [r for r in V.XF_RUNS if (r < 17 if sel is None else r in sel) and r not in repl]
            if 17 in runs:
                log('%s: warning: TLee_config.txt reads cov_17.root (total rate) in an unfolding; replace it with cov_xs.root '
                    '("Cov 1 cov_xs.root frac_cov_xf_mat_17 17 XS")' % where)
            for r in runs:
                add(name='xf:%02d' % r, kind='xf', cmd=['./bin/xf_cov_matrix', '-r%d' % r, '-h1'], out='hist_rootfiles/XsFlux/cov_%d.root' % r, deps=[])
        if 'xf_input.txt' in files or 'rw_sys_input.txt' in files:
            for name, rwfile in rw_systematics(files, where):
                for r, o in ((18, 'cov_rw_%s.root' % name), (19, 'cov_rw_cor_%s.root' % name)):
                    add(name='rwxs:%s:%d' % (name, r), kind='xs', cmd=['./bin/xs_cov_matrix', '-r%d' % r, '-wconfigurations/' + rwfile, '-t' + name, '-h1', '-u1'],
                        out='hist_rootfiles/XsFlux/' + o, deps=[])
        for n in sorted(gen_unisims(files, where)):
            add(name='genxs:%02d' % n, kind='xs', cmd=['./bin/xs_cov_matrix', '-r%d' % n, '-h1', '-u1'], out='hist_rootfiles/XsFlux/cov_xs_%d.root' % n, deps=[])
        if not a.no_det and 'det_input.txt' in files:
            outs = {}
            for t in V.table(files['det_input.txt']):
                outs.setdefault(int(t[2]), os.path.normpath(t[4]))
            for r, o in sorted(outs.items()):
                add(name='det:%02d' % r, kind='det', cmd=['./bin/det_cov_matrix', '-r%d' % r, '-h1', '-s%d' % V.DET_SEED], out=o, deps=[])
    for bset in a.breakdown:
        # as run_validation.py: the cv_input files whose file_ch cuts differ in <dir>/file_ch.txt converted again there
        sub, tflag, cprefix, pname = V.BREAKDOWNS[bset]
        bfc = V.breakdown_file_ch(a.base, config, sub)
        if bfc is None:
            raise rp.StepError('%s: no %s/file_ch.txt' % (where, sub))
        cuts, bcuts = V.file_ch_cuts(files.get('file_ch.txt', '')), V.file_ch_cuts(bfc)
        deps = []
        for i, t in enumerate(V.table(files['cv_input.txt'])):
            if cuts.get(t[3]) == bcuts.get(t[3]):
                deps.append('conv:%02d' % i)
                continue
            add(name='%s:%02d' % (cprefix, i), kind='conv', cmd=['./bin/convert_checkout_hist_xs', t[3], t[4]], cwd=sub,
                out=os.path.join(sub, os.path.normpath(t[4])), deps=[], file=t[3], over={'file_ch.txt': bfc})
            deps.append('%s:%02d' % (cprefix, i))
        opts = a.breakdown_opts.split()
        if not any(o.startswith('-t') for o in opts):
            opts.append(tflag)
        add(name=pname, kind='plot', cmd=['./bin/plot_hist'] + opts + ['-b1', '-q1'], cwd=sub,
            out=os.path.join(sub, 'selection.pdf'), deps=deps, over={'file_ch.txt': bfc})
    # signature: the command and the configuration files (TLee_config.txt matters to which tasks exist, not to their outputs)
    h_all = hashlib.md5(''.join(k + files[k] for k in sorted(files) if k != 'TLee_config.txt').encode()).hexdigest()
    for t in tasks:
        t['sig'] = ' '.join(t['cmd']) + ' | ' + h_all
        if t.get('over'):
            t['sig'] += ' ' + hashlib.md5(''.join(k + v for k, v in sorted(t['over'].items())).encode()).hexdigest()
    return files, tasks


def quiet(fn, files, where):
    '''a run_validation.py parser (rw_systematics, gen_unisims) without its warnings about the "Cov" rows: those check the
    total-rate file names, the unfolding reads the response-only ones'''
    log_v = V.log
    V.log = lambda msg: None if 'no "Cov" row' in msg else log_v(msg)
    try:
        return fn(files, where)
    finally:
        V.log = log_v


def rw_systematics(files, where):
    return quiet(V.rw_systematics, files, where)


def gen_unisims(files, where):
    return quiet(V.gen_unisims, files, where)


def summarize(configs, a, state):
    '''<work dir>/summary.txt: per configuration, the state of every task and whether its output exists'''
    L = ['run_unfold.py summary, %s' % time.strftime('%Y-%m-%d %H:%M:%S'), '']
    for c, (files, tasks, _, _) in configs.items():
        w = V.work_dir(c, a)
        n_done = sum(V.done(state, '%s:%s' % (c, t['name']), t) for t in tasks)
        L.append('%s/%s: %d / %d tasks done' % (a.base, c, n_done, len(tasks)))
        for t in tasks:
            st = state.data.get('%s:%s' % (c, t['name']), {})
            s = 'done' if V.done(state, '%s:%s' % (c, t['name']), t) else ('changed' if st.get('status') == 'done' else st.get('status', 'pending'))
            o = t.get('final') or t['out']
            L.append('  %-10s %-18s %-55s %s' % (s, t['name'], o, '' if os.path.exists(os.path.join(w, o)) else '(missing)'))
        L.append('')
    open(os.path.join(a.val_dir, 'summary.txt'), 'w').write('\n'.join(L) + '\n')
    log('summary: %s' % os.path.join(a.val_dir, 'summary.txt'))


def save(configs, a, state):
    '''--save: a copy of every configuration whose tasks are all done (and not yet saved with these outputs), in the layout
    of save_config.pl: <save dir>/hist_rootfiles_<config.txt>_<N>/ with hist_rootfiles/, mcstat/, merge.root, merge_xs.root,
    configuration/, logs/, plots/<breakdown dirs>'''
    for c, (files, tasks, _, _) in configs.items():
        if not all(V.done(state, '%s:%s' % (c, t['name']), t) for t in tasks):
            log('%s: not every task done, not saved' % c)
            continue
        key = '%s:save' % c
        sig = hashlib.md5(''.join(t['sig'] for t in tasks).encode()).hexdigest()
        if state.data.get(key, {}).get('sig') == sig:
            log('%s: already saved in %s' % (c, state.data[key].get('saved')))
            continue
        w = V.work_dir(c, a)
        name = open(os.path.join(w, 'config.txt')).read().strip()
        n = 0
        while os.path.exists(os.path.join(a.save_dir, 'hist_rootfiles_%s_%d' % (name, n))):
            n += 1
        dest = os.path.join(a.save_dir, 'hist_rootfiles_%s_%d' % (name, n))
        if a.dry_run:
            log('%s: would save to %s' % (c, dest))
            continue
        shutil.copytree(os.path.join(w, 'hist_rootfiles'), dest)
        for d in ('mcstat', 'logs'):
            if os.path.isdir(os.path.join(w, d)):
                shutil.copytree(os.path.join(w, d), os.path.join(dest, d))
        shutil.copytree(os.path.join(w, 'configurations'), os.path.join(dest, 'configuration'))
        for f in ('merge.root', 'merge_xs.root', 'config.txt'):
            if os.path.exists(os.path.join(w, f)):
                shutil.copyfile(os.path.join(w, f), os.path.join(dest, f))
        for bset in a.breakdown:
            sub = V.BREAKDOWNS[bset][0]
            if os.path.isdir(os.path.join(w, sub)):
                V.save_breakdown(w, dest, sub)
        state.update(key, sig=sig, saved=dest)
        log('%s: saved in %s' % (c, dest))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--configs', default='', help='comma separated configurations, folders of the base folder (e.g. '
                    'nuwro/KEmuon_1d/unfold); needed except with --reset')
    ap.add_argument('--base', default='opendata2', help='base folder in numuCCana/configurations (default opendata2)')
    ap.add_argument('--work-dir', default=os.path.join(ANA, 'unfolding'), help='work directories and summary (default numuCCana/unfolding)')
    ap.add_argument('--cv-only', action='store_true', help='only the conversion and merge_xs (the CV), also for configurations not called "truth"')
    ap.add_argument('--no-det', action='store_true', help='no detector systematics (no det tasks)')
    ap.add_argument('-j', '--jobs', type=int, default=4, help='local: tasks at the same time (default 4)')
    ap.add_argument('--bin-dir', default=os.path.join(rp.TOP, 'bin'), help='local: the apps')
    ap.add_argument('--grid', action='store_true', help='run the tasks as grid jobs (on a gpvm)')
    ap.add_argument('--app-dir', default=rp.TOP, help='--grid: directory with bin/, lib/, lib64/ for the code tarball')
    ap.add_argument('--wait', action='store_true', help='--grid: follow until everything is done')
    ap.add_argument('--poll', type=int, default=300)
    ap.add_argument('--max-tries', type=int, default=2)
    ap.add_argument('--dry-run', action='store_true')
    ap.add_argument('--status', action='store_true')
    ap.add_argument('--reset', default=None, help='regular expression on "<config>:<task>": forget those tasks, then exit')
    ap.add_argument('--summary', action='store_true', help='only rewrite <work dir>/summary.txt')
    ap.add_argument('--save', action='store_true', help='at the end, copy every configuration with all its tasks done to '
                    '<save dir>/hist_rootfiles_<config.txt>_<N> (as save_config.pl)')
    ap.add_argument('--save-dir', default=ANA, help='--save: where (default numuCCana)')
    ap.add_argument('--breakdown', nargs='?', const='xs', default='', help='also the plot_hist breakdown plots of these category '
                    'sets (comma separated; alone: xs), as run_validation.py')
    ap.add_argument('--breakdown-opts', default='-r0 -e1', help='--breakdown: plot_hist options (default "-r0 -e1": statistical '
                    'errors, there is no TLee covariance here; -b1 -q1 and the set\'s -t are added)')
    a = ap.parse_args()
    a.breakdown = [x for x in a.breakdown.split(',') if x]
    bad = [x for x in a.breakdown if x not in V.BREAKDOWNS]
    if bad:
        ap.error('--breakdown: unknown set(s) %s (known: %s)' % (', '.join(bad), ', '.join(V.BREAKDOWNS)))
    if '-e3' in a.breakdown_opts.split():
        ap.error('--breakdown-opts -e3 needs the TLee covariance matrix, which run_unfold.py does not make')
    if not a.configs and not a.reset:
        ap.error('--configs is needed')
    a.val_dir = os.path.abspath(a.work_dir)            # the name the run_validation.py functions use
    os.makedirs(a.val_dir, exist_ok=True)
    state = State(os.path.join(a.val_dir, 'state.json'), dry=a.dry_run or a.status)

    configs = {}
    for c in [x for x in a.configs.split(',') if x]:
        files, tasks = build_tasks(c, a)
        configs[c] = [files, tasks, None, None]

    if a.status:
        for c, (files, tasks, _, _) in configs.items():
            for t in tasks:
                st = state.data.get('%s:%s' % (c, t['name']), {})
                s = st.get('status', 'pending') if (st.get('status') != 'done' or st.get('sig') == t['sig']) else 'changed'
                print('%-12s %-34s %-18s %s' % (s, c, t['name'], st.get('error') or ''))
        return 0
    if a.summary:
        summarize(configs, a, state)
        return 0
    lockf = open(os.path.join(a.val_dir, '.lock'), 'w')
    if not a.dry_run:
        try:
            fcntl.flock(lockf, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            print('another run_unfold.py is using %s' % a.val_dir)
            return 1
    if a.reset:
        names = [n for n in list(state.data) if re.search(a.reset, n)]
        for n in names:
            state.data.pop(n)
        state.save()
        print('forgot %d tasks: %s' % (len(names), ' '.join(names)))
        return 0

    for c, v in configs.items():
        V.setup(c, v[0], a)
        V.setup_breakdown(c, v[0], v[1], a)
    todo = [(c, t) for c, (_, tasks, _, _) in configs.items() for t in tasks if not V.done(state, '%s:%s' % (c, t['name']), t)]

    if a.grid:
        problems = []
        for c, v in configs.items():
            v[2], p, v[3] = V.to_grid(v[0], with_det=not a.no_det)
            problems += ['%s: %s' % (c, x) for x in p]
        if problems:
            print('inputs not usable on the grid:\n  ' + '\n  '.join(problems))
            return 1
        g = G.Grid(os.path.join(a.val_dir, 'grid'), a.app_dir, dry=a.dry_run, log=log)
        while True:
            n = V.run_grid(configs, a, state, g)
            if not a.wait or a.dry_run or not n:
                break
            log('%d grid jobs running, next check in %d s' % (n, a.poll))
            time.sleep(a.poll)
        if not a.dry_run:
            summarize(configs, a, state)
        if a.save:
            save(configs, a, state)
        left = [(c, t['name']) for c, (_, tasks, _, _) in configs.items() for t in tasks if not V.done(state, '%s:%s' % (c, t['name']), t)]
        log('%d tasks not done%s' % (len(left), (': ' + ' '.join('%s:%s' % x for x in left[:20])) if left else ''))
        return 1 if left else 0

    if a.dry_run:
        for c, t in todo:
            print('%-34s %-18s (cd %s; %s%s)' % (c, t['name'], os.path.join(V.work_dir(c, a), t.get('cwd', '')), ' '.join(t['cmd']),
                                                ' > ' + t['log_to'] if t.get('log_to') else ''))
        print('%d tasks to run' % len(todo))
        if a.save:
            save(configs, a, state)
        return 0
    apps = sorted(set(t['cmd'][0][len('./bin/'):] if t['cmd'][0].startswith('./bin/') else 'merge_hist' for _, (_, ts, _, _) in configs.items() for t in ts))
    for x in apps:
        if not os.access(os.path.join(a.bin_dir, x), os.X_OK):
            print('no %s in %s' % (x, a.bin_dir))
            return 1
    p = subprocess.run(['ldd', os.path.join(a.bin_dir, 'merge_hist_xs')], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    missing = [l.strip() for l in p.stdout.split('\n') if 'not found' in l]
    if missing:
        print('the apps cannot load their libraries (%d problems, e.g. "%s"): set up uboonecode in the SL7 container first'
              % (len(missing), missing[0]))
        return 1
    host, busy = socket.gethostname(), []
    for c, t in todo:
        st = state.data.get('%s:%s' % (c, t['name']), {})
        if st.get('status') != 'running':
            continue
        if st.get('host') == host and (not st.get('pid') or not rp.pid_alive(st['pid'])):
            continue
        busy.append('%s:%s (started %s on %s, pid %s)' % (c, t['name'], st.get('started'), st.get('host') or '?', st.get('pid') or '?'))
    if busy:
        print('marked running by another run:\n  ' + '\n  '.join(busy) +
              '\nmake sure that run has ended (its processes too), then forget these with --reset \'<config>:<task>$\'')
        return 1

    def stop(signum, frame):
        log('stopping (signal %d), killing the running apps' % signum)
        rp.STOP.set()
        for pid in list(rp.RUNNING):
            try:
                os.killpg(pid, signal.SIGTERM)
            except OSError:
                pass
    signal.signal(signal.SIGINT, stop)
    signal.signal(signal.SIGTERM, stop)
    failed, running = set(), {}
    from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
    with ThreadPoolExecutor(max(1, a.jobs)) as pool:
        while True:
            for c, t in todo:
                key = '%s:%s' % (c, t['name'])
                if len(running) >= max(1, a.jobs) or rp.STOP.is_set():
                    break
                if key in running.values() or key in failed or V.done(state, key, t):
                    continue
                by = dict((x['name'], x) for x in configs[c][1])
                if any('%s:%s' % (c, d) in failed for d in t['deps']):
                    failed.add(key)
                    continue
                if not all(V.done(state, '%s:%s' % (c, d), by[d]) for d in t['deps']):
                    continue
                running[pool.submit(V.run_local, c, t, a, state)] = key
            if not running:
                break
            fin, _ = wait(list(running), timeout=5, return_when=FIRST_COMPLETED)
            for fu in fin:
                key = running.pop(fu)
                if not fu.result():
                    failed.add(key)
    summarize(configs, a, state)
    if a.save:
        save(configs, a, state)
    log('%d tasks failed or not run%s' % (len(failed), (': ' + ' '.join(sorted(failed))) if failed else ''))
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
