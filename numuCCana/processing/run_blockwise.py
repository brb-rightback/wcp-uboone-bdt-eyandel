#!/usr/bin/env python3
# Blockwise Wiener-SVD unfolding (arXiv:2401.04065) of several cross-section measurements of numuCCana: each measurement
# unfolded separately (its own Ac), the covariance of every systematic built jointly from the universes of all of them, so the
# results come with the covariance between the measurements. Reuses run_unfold.py (the per-measurement chain) and
# run_validation.py (work directories, state, local running); the new steps are the apps make_cov_blockwise,
# convert_wiener_blockwise, print_xs_blockwise and the existing wiener_example.
#
# A blockwise configuration is a folder of numuCCana/configurations/<base> (it inherits the files of the levels above, e.g.
# cv_input.txt) with a blockwise.txt:
#   meas <measurement configuration> [truth <truth configuration>]   e.g. meas nuwro/KEmuon_1d/unfold truth nuwro/KEmuon_1d/truth
#   unfold <name> <C_type> <norm> [<Wiener filter: 1 regularized (default), 0 not>]   e.g. unfold reg 2 0.5, unfold noreg 2 0.5 0
# The measurements are the blocks, in this order; the truth configurations (fake data) give the closure test (unfolded vs Ac * truth).
# Its cov_input.txt is written from the measurements' ones (their channels one after the other, observation and covariance
# channels renumbered, the copy index _<k> appended to the names of measurement k >= 2), so the bins of the blockwise
# matrices are those of the measurements one after the other.
#
# Tasks:
#   every measurement (and truth) configuration: those of run_unfold.py (conversion, merge_xs + mcstat/xs_tot.log, xs_cov_matrix
#     -r17 / -r18, -r19 per reweighting systematic / -r<N> per generator unisim, all with -u1: each universe saved), in its
#     run_unfold.py work directory (numuCCana/unfolding/<config with / as _>), shared with run_unfold.py
#   the blockwise configuration (numuCCana/unfolding/<blockwise config>):
#     stat_pred / stat_data   stat_pred_cov_matrix / stat_cov_matrix -r0 -h1 -s7: the bootstrapped MC / data statistics
#     xf:<N>                  xf_cov_matrix -r<N> -h1, N = the flux / reinteraction files the measurements read (1-16; data)
#     det:<N>                 det_cov_matrix -r<N> -h1 -s7 (det_input.txt; data, not with --no-det)
#     combine:<component>     make_cov_blockwise: one per universe file type (xs, rw_<name>, rwcor_<name>, gen<N>), also the
#                             check of each measurement's block against the standard output of xs_cov_matrix (in its log)
#     convert                 convert_wiener_blockwise -> blockwise/wiener<k>.root, wiener.root
#     unfold:<variant>:<k>    wiener_example blockwise/wiener<k>.root blockwise/output<k>_<variant>.root <C_type> <norm> [<filter>]
#     stitch:<variant>        print_xs_blockwise -> blockwise/results_<variant>.root and .txt (the result, chi2 of the closure)
#     plot:<variant>          plot_xs_blockwise -> blockwise/plots_<variant>/: the cross sections (combined, per 0p / Np) with
#                             every generator's prediction smeared with Ac (GENIE, the unfolding model, and the true cross sections
#                             of the truth configurations of every generator folder that has the measurement, e.g. GiBUU, NuWro,
#                             NEUT) and their chi2/ndf, Ac, covariance, correlation, uncertainty breakdown; plots.pdf, chi2_summary.txt
#   With --standard the systematics of each measurement are its standard xs_cov_matrix matrices (no covariance between the
#   measurements; outputs in standard/ instead of blockwise/): the same unfolded result and uncertainties of each measurement as
#   blockwise, a check of the blockwise chain.
#
# Systematics: those the measurements' TLee_config.txt read (the "XsFlux" list and the reweighting / generator unisim files of
# the configuration): fake data XS (+ POT and target) + the reweighting systematics + the GiBUU unisim; data also flux,
# reinteraction (xf runs), detector and the additional (dirt) uncertainty of channels with #add_sys > 0. Statistics: CNP data and
# xs_tot.log MC statistics, their bootstrapped correlations (seed 7) between the measurements.
#
# Local (SL7 container with uboonecode set up; the apps of bin/):
#   python3 numuCCana/processing/run_blockwise.py --base fakedata --blockwise nuwro/blockwise_muon -j 2
# --measurements KEmuon_1d,costhetamu_1d: only those (a substring of the measurement configuration) as the blocks;
# --only / --from <stage>: run only that stage / from that stage on (stages: meas, config, combine, convert, unfold, stitch);
# --status, --reset <regex>, --dry-run as run_unfold.py (the same work directory and state).
import argparse, fcntl, hashlib, os, re, signal, socket, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_unfold as RU
import run_validation as V
import run_production as rp
from run_production import State, log

ANA = V.ANA
CONF = V.CONF
SEED = 7                                                  # every bootstrap: reproducible
STAGES = ['meas', 'config', 'combine', 'convert', 'unfold', 'stitch', 'plot']
GEN_LABEL = {'gibuu': 'GiBUU', 'nuwro': 'NuWro', 'neut': 'NEUT'}   # legend names of the generator folders
# the generator of a fake-data folder: its name up to the first "_" (nuwro_E: the NuWro sample with other systematics)
gen_label = lambda g: GEN_LABEL.get(g.split('_')[0], g)
V.GRID_RES.setdefault('combine', ('4GB', '2h'))


def read_blockwise(text, where):
    '''(measurements [(config, truth config or None)], unfolding variants [(name, C_type, norm, filter)]) of a blockwise.txt'''
    meas, variants = [], []
    for l in text.split('\n'):
        t = l.split('#')[0].split()
        if not t:
            continue
        if t[0] == 'meas' and len(t) in (2, 4) and (len(t) == 2 or t[2] == 'truth'):
            meas.append((t[1], t[3] if len(t) == 4 else None))
        elif t[0] == 'unfold' and len(t) in (4, 5):
            variants.append((t[1], t[2], t[3], t[4] if len(t) == 5 else '1'))
        else:
            raise rp.StepError('%s/blockwise.txt: cannot read "%s"' % (where, l.strip()))
    if not meas:
        raise rp.StepError('%s/blockwise.txt: no measurement' % where)
    if not variants:
        variants = [('reg', '2', '0.5', '1'), ('noreg', '2', '0.5', '0')]
    return meas, variants


def cov_rows(text):
    '''the channel rows of a cov_input.txt (token lists, before "End")'''
    rows = []
    for l in text.split('\n'):
        t = l.split()
        if not t or t[0].startswith('#') or t[0] == 'Name:':
            continue
        if t[0] == 'End':
            break
        if len(t) >= 13:
            rows.append(t)
    return rows


def blockwise_cov_input(meas_files):
    '''the cov_input.txt of the blockwise configuration: the measurements' channels one after the other, observation and
    covariance channels renumbered, the copy index _<k> appended to the names of measurement k >= 2 (cuts.h strips it)'''
    out, obs0, cov0 = [], 0, 0
    for k, files in enumerate(meas_files):
        rows = cov_rows(files['cov_input.txt'])
        # no comment lines: CovMatrix reads cov_input.txt as 14 fields per channel up to the "End" row and does not skip
        # comments (a "#" line leaves the stream failed and the reading loop never ends)
        mo = mc = 0
        for t in rows:
            t = list(t)
            if k > 0:
                t[0] = '%s_%d' % (t[0], k + 1)
            o, c = int(t[5]), int(t[10])
            t[5] = str(o + obs0) if o > 0 else t[5]
            t[10] = str(c + cov0) if c > 0 else t[10]
            mo, mc = max(mo, o), max(mc, c)
            out.append('%-55s %-24s %5s %8s %8s %5s %3s %3s %5s %3s %5s %3s  %-30s %s' % tuple(t[:14]))
        obs0 += mo
        cov0 += mc
    out.append('End                                     End             -1      -1      -1      -1      -1              -1      -1              -1              -1              -1      end             -1')
    out.append('Name:                                   #Var:           #bin    #start  #end    #obs    #xs_flux        #det    #add_sys        #same_mc        #cov_sec        #file   #weight         #lee')
    return '\n'.join(out) + '\n'


def config_files(base, config):
    '''{file name: text} of a configuration, every level's *.txt (as run_unfold.config_files, nothing required)'''
    out = {}
    d = os.path.join(CONF, base)
    for level in [''] + config.split('/'):
        d = os.path.join(d, level) if level else d
        if not os.path.isdir(d):
            raise rp.StepError('no configuration folder %s' % d)
        for f in sorted(os.listdir(d)):
            if f.endswith('.txt') and os.path.isfile(os.path.join(d, f)):
                out[f] = open(os.path.join(d, f)).read()
    return out


def universe_types(mtasks):
    '''the universe files of a measurement's xs_cov_matrix tasks: [(component, task, universe file, standard file, matrix)]'''
    out = []
    for t in mtasks:
        m = re.match(r'^(xs:17|rwxs:(.+):(18|19)|genxs:(\d+))$', t['name'])
        if not m:
            continue
        if t['name'] == 'xs:17':
            out.append(('xs', t['name'], 'XsVars1.root', t['out'], 'cov_xf_mat_17'))
        elif m.group(2):
            name, r = m.group(2), m.group(3)
            out.append(('%s_%s' % ('rw' if r == '18' else 'rwcor', name), t['name'],
                        '%sVars_%s_1.root' % ('rw' if r == '18' else 'rwcor', name), t['out'], 'cov_xf_mat_%s' % r))
        else:
            n = int(m.group(4))
            out.append(('gen%d' % n, t['name'], 'gen%dVars1.root' % n, t['out'], 'cov_xf_mat_%d' % n))
    return out


def build(a):
    '''{config: (files, tasks, generated files {path in the work directory: text})}, the blockwise configuration last'''
    bw = a.blockwise
    bfiles = config_files(a.base, bw)
    if 'blockwise.txt' not in bfiles:
        raise rp.StepError('%s/%s: no blockwise.txt' % (a.base, bw))
    meas, variants = read_blockwise(open(os.path.join(CONF, a.base, bw, 'blockwise.txt')).read(), '%s/%s' % (a.base, bw))
    if a.measurements:
        sel = [x for x in a.measurements.split(',') if x]
        meas = [m for m in meas if any(s in m[0] for s in sel)]
        if not meas:
            raise rp.StepError('--measurements %s: none of the measurements of blockwise.txt' % a.measurements)
    configs = {}
    mfiles, mtypes = [], []
    for mc, tc in meas:
        files, tasks = RU.build_tasks(mc, a)
        # only what the blockwise chain needs (flux / det come from the blockwise configuration, merge.root is for TLee)
        tasks = [t for t in tasks if re.match(r'^(conv:\d+|merge_xs|xs:17|rwxs:.+|genxs:\d+)$', t['name'])]
        for t in tasks:
            t['stage'] = 'meas'
            t['deps'] = ['%s:%s' % (mc, d) for d in t['deps']]    # run_unfold.py: names within the configuration
        configs[mc] = (files, tasks, {})
        mfiles.append(files)
        mtypes.append(universe_types(tasks))
        if tc:
            files, tasks = RU.build_tasks(tc, a)
            for t in tasks:
                t['stage'] = 'meas'
                t['deps'] = ['%s:%s' % (tc, d) for d in t['deps']]
            configs[tc] = (files, tasks, {})
    # the truth configurations of the same measurements in the other generator folders (their predictions in the plots)
    others = {}                                          # measurement index -> [(generator folder, truth configuration)]
    for k, (mc, tc) in enumerate(meas):
        if not tc:
            continue
        g0, rest = tc.split('/', 1)
        seen = {gen_label(g0)}                             # one prediction per generator (the first folder of each)
        for g in sorted(os.listdir(os.path.join(CONF, a.base))):
            if gen_label(g) in seen or not os.path.isdir(os.path.join(CONF, a.base, g, rest)):
                continue
            seen.add(gen_label(g))
            oc = '%s/%s' % (g, rest)
            others.setdefault(k, []).append((g, oc))
            if oc not in configs:
                files, tasks = RU.build_tasks(oc, a)
                for t in tasks:
                    t['stage'] = 'meas'
                    t['deps'] = ['%s:%s' % (oc, d) for d in t['deps']]
                configs[oc] = (files, tasks, {})
    # the same universe types in every measurement
    comps = [x[0] for x in mtypes[0]]
    for (mc, _), ty in zip(meas, mtypes):
        if [x[0] for x in ty] != comps:
            raise rp.StepError('%s: systematics %s, %s: %s (the measurements need the same xs_cov_matrix runs)'
                               % (meas[0][0], comps, mc, [x[0] for x in ty]))

    # the blockwise configuration: its cov_input.txt (written in the configuration folder), statistics, flux / det
    text = blockwise_cov_input(mfiles)
    path = os.path.join(CONF, a.base, bw, 'cov_input.txt')
    if not os.path.exists(path) or open(path).read() != text:
        if not a.dry_run and not a.status:
            open(path, 'w').write(text)
            log('wrote %s (%d measurements)' % (path, len(meas)))
    bfiles['cov_input.txt'] = text
    btasks, gen = [], {}
    add = lambda **kw: btasks.append(kw)
    add(name='stat_pred', kind='stat', stage='config', cmd=['./bin/stat_pred_cov_matrix', '-r0', '-h1', '-s%d' % SEED],
        out='hist_rootfiles/run_pred_stat.root', final='mcstat/run_pred_stat.root', deps=[])
    add(name='stat_data', kind='stat', stage='config', cmd=['./bin/stat_cov_matrix', '-r0', '-h1', '-s%d' % SEED],
        out='hist_rootfiles/run_data_stat.root', final='mcstat/run_data_stat.root', deps=[])
    xf = set()
    for files in mfiles:
        sel, repl = RU.tlee_flux_files(files.get('TLee_config.txt', ''))
        xf |= set(r for r in V.XF_RUNS if r < 17 and (sel is None or r in sel) and r not in repl)
    if xf and 'xf_input.txt' not in bfiles:
        raise rp.StepError('%s/%s: the measurements read the flux files %s, no xf_input.txt' % (a.base, bw, sorted(xf)))
    for r in sorted(xf):
        add(name='xf:%02d' % r, kind='xf', stage='config', cmd=['./bin/xf_cov_matrix', '-r%d' % r, '-h1'],
            out='hist_rootfiles/XsFlux/cov_%d.root' % r, deps=[])
    dets = {}
    if not a.no_det and 'det_input.txt' in bfiles and any('det_input.txt' in f for f in mfiles):
        for t in V.table(bfiles['det_input.txt']):
            dets.setdefault(int(t[2]), os.path.normpath(t[4]))
        for r, o in sorted(dets.items()):
            add(name='det:%02d' % r, kind='det', stage='config', cmd=['./bin/det_cov_matrix', '-r%d' % r, '-h1', '-s%d' % SEED], out=o, deps=[])

    sub = 'standard' if a.standard else 'blockwise'
    wd = lambda c: '../' + c.replace('/', '_')           # a measurement's work directory, from the blockwise one
    key = lambda c, n: '%s:%s' % (c, n)
    dirt = any(float(t[8]) > 0 for f in mfiles for t in cov_rows(f['cov_input.txt']))

    # universes -> blockwise covariance, one per type (with the check against the standard matrices)
    if not a.standard:
        for i, comp in enumerate(comps):
            lst = ''.join('%s/%s %s/%s %s\n' % (wd(mc), mtypes[k][i][2], wd(mc), mtypes[k][i][3], mtypes[k][i][4])
                          for k, (mc, _) in enumerate(meas))
            gen['blockwise/universes_%s.txt' % comp] = lst
            add(name='combine:%s' % comp, kind='combine', stage='combine',
                cmd=['./bin/make_cov_blockwise', '-iblockwise/universes_%s.txt' % comp, '-oblockwise/cov_%s_blockwise.root' % comp],
                out='blockwise/cov_%s_blockwise.root' % comp, deps=[key(mc, mtypes[k][i][1]) for k, (mc, _) in enumerate(meas)],
                inputs=['blockwise/universes_%s.txt' % comp])

    # convert: the measurements, the statistics correlations, the components
    L = ['# written by run_blockwise.py'] + ['meas %s' % wd(mc) for mc, _ in meas]
    L += ['pred_stat mcstat/run_pred_stat.root', 'data_stat mcstat/run_data_stat.root']
    deps = [key(mc, 'merge_xs') for mc, _ in meas] + [key(bw, 'stat_pred'), key(bw, 'stat_data')]
    for i, comp in enumerate(comps):
        if a.standard:
            L += ['block %s %d %s/%s frac_cov_xf_mat_%s' % (comp, k + 1, wd(mc), mtypes[k][i][3], mtypes[k][i][4].split('_')[-1])
                  for k, (mc, _) in enumerate(meas)]
            deps += [key(mc, mtypes[k][i][1]) for k, (mc, _) in enumerate(meas)]
        else:
            f = 'blockwise/cov_%s_blockwise.root' % comp
            L.append('frac %s %s frac_cov_blockwise' % (comp, f))
            if comp == 'xs':                              # POT and target once, from the GENIE XS file
                L += ['frac pot %s frac_cov_pot_blockwise' % f, 'frac target %s frac_cov_target_blockwise' % f]
            deps.append(key(bw, 'combine:%s' % comp))
    for r in sorted(xf):
        L.append('frac %s hist_rootfiles/XsFlux/cov_%d.root frac_cov_xf_mat_%d' % ('flux' if r <= 13 else 'geant', r, r))
        deps.append(key(bw, 'xf:%02d' % r))
    for r, o in sorted(dets.items()):
        L.append('frac det %s frac_cov_det_mat_%d' % (o, r))
        deps.append(key(bw, 'det:%02d' % r))
    if dirt:
        L.append('add dirt')
    gen['%s/convert_input.txt' % sub] = '\n'.join(L) + '\n'
    add(name='convert', kind='convert', stage='convert', cmd=['./bin/convert_wiener_blockwise', '-i%s/convert_input.txt' % sub, '-o' + sub],
        out='%s/wiener.root' % sub, log_to='%s/convert.txt' % sub, deps=deps, inputs=['%s/convert_input.txt' % sub])

    # unfold every block with every variant, then stitch
    for v, ctype, norm, filt in variants:
        ups = []
        for k in range(len(meas)):
            o = '%s/output%d_%s.root' % (sub, k + 1, v)
            # wiener_example returns 1 at the end: success = its output written
            cmd = './bin/wiener_example %s/wiener%d.root %s %s %s %s; test -s %s' % (sub, k + 1, o, ctype, norm, filt, o)
            add(name='unfold:%s:%d' % (v, k + 1), kind='unfold', stage='unfold', cmd=['bash', '-c', cmd], out=o, deps=[key(bw, 'convert')])
            ups.append(key(bw, 'unfold:%s:%d' % (v, k + 1)))
        P = ['# written by run_blockwise.py', 'full %s/wiener.root' % sub]
        tdeps = []
        for k, (mc, tc) in enumerate(meas):
            P.append('meas %s/output%d_%s.root %s/configurations/xs_real_bin.txt%s' % (sub, k + 1, v, wd(mc), (' %s/merge_xs.root' % wd(tc)) if tc else ''))
            if tc:
                tdeps.append(key(tc, 'merge_xs'))
        gen['%s/print_input_%s.txt' % (sub, v)] = '\n'.join(P) + '\n'
        add(name='stitch:%s' % v, kind='stitch', stage='stitch', cmd=['./bin/print_xs_blockwise', '-i%s/print_input_%s.txt' % (sub, v), '-o%s/results_%s.root' % (sub, v)],
            out='%s/results_%s.root' % (sub, v), log_to='%s/results_%s.txt' % (sub, v), deps=ups + tdeps, inputs=['%s/print_input_%s.txt' % (sub, v)])
        # plots: the result with the predictions of every generator (the fake-data generator's own truth and the others')
        g0 = bw.split('/')[0]
        Q = ['# written by run_blockwise.py', 'results %s/results_%s.root' % (sub, v),
             'fakedata %s' % gen_label(g0) if a.base == 'fakedata' else '# data',
             'title %s%s: C_type %s, norm %s%s' % ('standard covariances, ' if a.standard else '', v, ctype, norm, '' if filt != '0' else ', no Wiener filter'),
             'out %s/plots_%s' % (sub, v)]
        pdeps = [key(bw, 'stitch:%s' % v)]
        for k, (mc, tc) in enumerate(meas):
            Q.append('meas %d %s' % (k + 1, mc.split('/')[-2] if mc.count('/') >= 1 else mc))
            if tc:
                Q.append('pred %s %d %s/merge_xs.root' % (gen_label(g0), k + 1, wd(tc)))
            for g, oc in others.get(k, []):
                Q.append('pred %s %d %s/merge_xs.root' % (gen_label(g), k + 1, wd(oc)))
                pdeps.append(key(oc, 'merge_xs'))
        gen['%s/plot_input_%s.txt' % (sub, v)] = '\n'.join(Q) + '\n'
        add(name='plot:%s' % v, kind='plot', stage='plot', cmd=['./bin/plot_xs_blockwise', '-i%s/plot_input_%s.txt' % (sub, v)],
            out='%s/plots_%s/plots.pdf' % (sub, v), deps=pdeps, inputs=['%s/plot_input_%s.txt' % (sub, v)])
    if a.standard:                                       # the task names of the standard chain
        for t in btasks:
            if t['stage'] in ('convert', 'unfold', 'stitch', 'plot'):
                t['name'] = 'std_' + t['name']
                t['deps'] = [d.replace('%s:convert' % bw, '%s:std_convert' % bw).replace('%s:unfold:' % bw, '%s:std_unfold:' % bw)
                             .replace('%s:stitch:' % bw, '%s:std_stitch:' % bw) for d in t['deps']]
    configs[bw] = (bfiles, btasks, gen)

    # signatures: the run_unfold.py ones for the measurements; the blockwise configuration: the command, its configuration
    # files, the generated input lists and the signatures of the tasks it depends on (an input that changed reruns what follows)
    h_all = hashlib.md5(''.join(k + bfiles[k] for k in sorted(bfiles) if k != 'TLee_config.txt').encode()).hexdigest()
    sigs = {key(c, t['name']): t['sig'] for c, (_, ts, _) in configs.items() if c != bw for t in ts}
    for t in btasks:
        s = ' '.join(t['cmd']) + ' | ' + h_all + ''.join(' ' + hashlib.md5(gen[i].encode()).hexdigest() for i in t.get('inputs', []))
        s += ' | ' + hashlib.md5(''.join(sigs[d] for d in t['deps']).encode()).hexdigest()
        t['sig'] = s
        sigs[key(bw, t['name'])] = s
    return configs, meas, variants


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--blockwise', required=True, help='the blockwise configuration, a folder of the base folder with a blockwise.txt '
                    '(e.g. nuwro/blockwise_muon)')
    ap.add_argument('--base', default='fakedata', help='base folder in numuCCana/configurations (default fakedata)')
    ap.add_argument('--measurements', default='', help='comma separated: only the measurements of blockwise.txt containing one of these')
    ap.add_argument('--standard', action='store_true', help='each measurement\'s standard xs_cov_matrix matrices instead of the blockwise '
                    'ones (no covariance between the measurements; outputs in standard/): a check of the blockwise chain')
    ap.add_argument('--only', choices=STAGES, help='run only the tasks of this stage')
    ap.add_argument('--from', dest='from_stage', choices=STAGES, help='run the tasks of this stage and the following ones')
    ap.add_argument('--work-dir', default=os.path.join(ANA, 'unfolding'), help='work directories and state (default numuCCana/unfolding, '
                    'shared with run_unfold.py)')
    ap.add_argument('--no-det', action='store_true', help='no detector systematics')
    ap.add_argument('-j', '--jobs', type=int, default=2, help='tasks at the same time (default 2)')
    ap.add_argument('--bin-dir', default=os.path.join(rp.TOP, 'bin'), help='the apps')
    ap.add_argument('--dry-run', action='store_true')
    ap.add_argument('--status', action='store_true')
    ap.add_argument('--reset', default=None, help='regular expression on "<config>:<task>": forget those tasks, then exit')
    a = ap.parse_args()
    a.cv_only, a.breakdown, a.breakdown_opts, a.grid = False, [], '', False
    a.val_dir = os.path.abspath(a.work_dir)            # the name the run_validation.py functions use
    os.makedirs(a.val_dir, exist_ok=True)
    state = State(os.path.join(a.val_dir, 'state.json'), dry=a.dry_run or a.status)
    configs, meas, variants = build(a)

    if a.status:
        for c, (files, tasks, _) in configs.items():
            for t in tasks:
                st = state.data.get('%s:%s' % (c, t['name']), {})
                s = st.get('status', 'pending') if (st.get('status') != 'done' or st.get('sig') == t['sig']) else 'changed'
                print('%-12s %-34s %-22s %s' % (s, c, t['name'], st.get('error') or ''))
        return 0
    lockf = open(os.path.join(a.val_dir, '.lock'), 'w')
    if not a.dry_run:
        try:
            fcntl.flock(lockf, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            print('another run_unfold.py / run_blockwise.py is using %s' % a.val_dir)
            return 1
    if a.reset:
        names = [n for n in list(state.data) if re.search(a.reset, n)]
        for n in names:
            state.data.pop(n)
        state.save()
        print('forgot %d tasks: %s' % (len(names), ' '.join(names)))
        return 0

    stages = STAGES if not (a.only or a.from_stage) else ([a.only] if a.only else STAGES[STAGES.index(a.from_stage):])
    alltasks = {'%s:%s' % (c, t['name']): (c, t) for c, (_, ts, _) in configs.items() for t in ts}
    for c, (files, tasks, gen) in configs.items():
        if not a.dry_run:
            V.setup(c, files, a)
            w = V.work_dir(c, a)
            for p, text in gen.items():                  # the generated input lists (rewritten only when they change)
                os.makedirs(os.path.dirname(os.path.join(w, p)), exist_ok=True)
                if not os.path.exists(os.path.join(w, p)) or open(os.path.join(w, p)).read() != text:
                    open(os.path.join(w, p), 'w').write(text)
    todo = [k for k, (c, t) in alltasks.items() if t['stage'] in stages and not V.done(state, k, t)]

    if a.dry_run:
        for k in todo:
            c, t = alltasks[k]
            print('%-34s %-22s (cd %s; %s%s)' % (c, t['name'], V.work_dir(c, a), ' '.join(t['cmd']), ' > ' + t['log_to'] if t.get('log_to') else ''))
        print('%d tasks to run' % len(todo))
        return 0
    apps = set()
    for k in todo:
        for w_ in ' '.join(alltasks[k][1]['cmd']).split():
            if w_.startswith('./bin/'):
                apps.add(w_[len('./bin/'):])
    for x in sorted(apps):
        if not os.access(os.path.join(a.bin_dir, x), os.X_OK):
            print('no %s in %s (build the framework first)' % (x, a.bin_dir))
            return 1
    p = subprocess.run(['ldd', os.path.join(a.bin_dir, 'merge_hist_xs')], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    missing = [l.strip() for l in p.stdout.split('\n') if 'not found' in l]
    if missing:
        print('the apps cannot load their libraries (%d problems, e.g. "%s"): set up uboonecode in the SL7 container first'
              % (len(missing), missing[0]))
        return 1
    host, busy = socket.gethostname(), []
    for k in todo:
        st = state.data.get(k, {})
        if st.get('status') == 'running' and not (st.get('host') == host and (not st.get('pid') or not rp.pid_alive(st['pid']))):
            busy.append('%s (started %s on %s, pid %s)' % (k, st.get('started'), st.get('host') or '?', st.get('pid') or '?'))
    if busy:
        print('marked running by another run:\n  ' + '\n  '.join(busy) + '\nmake sure that run has ended, then forget these with --reset')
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
            for k in todo:
                c, t = alltasks[k]
                if len(running) >= max(1, a.jobs) or rp.STOP.is_set():
                    break
                if k in running.values() or k in failed or V.done(state, k, t):
                    continue
                if any(d in failed for d in t['deps']):
                    failed.add(k)
                    continue
                if not all(V.done(state, d, alltasks[d][1]) for d in t['deps']):
                    if not any(d in todo for d in t['deps'] if not V.done(state, d, alltasks[d][1])):
                        log('%s: waits for %s, not in the selected stages' % (k, ', '.join(d for d in t['deps'] if not V.done(state, d, alltasks[d][1]))))
                        failed.add(k)
                    continue
                running[pool.submit(V.run_local, c, t, a, state)] = k
            if not running:
                break
            fin, _ = wait(list(running), timeout=5, return_when=FIRST_COMPLETED)
            for fu in fin:
                k = running.pop(fu)
                if not fu.result():
                    failed.add(k)
    sub = 'standard' if a.standard else 'blockwise'
    for v in variants:
        r = os.path.join(V.work_dir(a.blockwise, a), sub, 'results_%s.txt' % v[0])
        if os.path.exists(r):
            log('results %s: %s' % (v[0], r))
    log('%d tasks failed or not run%s' % (len(failed), (': ' + ' '.join(sorted(failed))) if failed else ''))
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
