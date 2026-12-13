#!/usr/bin/env python3
# Configurations of the fake-data studies in the framework (numuCCana/configurations/fakedata/), mirroring the final
# forward-folding method tests (numucc/studies/forward_folding: ff_allc_assess.py / ff_datamc_assess.py): 4 channels with the
# PorL set noPandora (cuts.h numuCC_part_bdt_4chnoP_*), covariance G + P + M (GiBUU unisim + each generator's own
# proton-KE and muon cos(theta) x Emu data-driven reweighting functions) on top of the GENIE XS covariance, GENIE runs 4b, 4c,
# 4d, 5 as the MC, and GiBUU / NuWro / NEUT (run 4c, full samples) as the fake data.
#
# Layout (setup_config.pl / run_validation.py copy the *.txt of every level of the path, later levels override):
#   fakedata/                        xf_file_ch.txt, gen_unisim_input.txt (common to all generators)
#   fakedata/<gen>/                  cv_input.txt, file_ch.txt (the fake data as the "data" row), xf_input.txt, gen_sys_input.txt
#                                    (data POT = the fake-data POT), rw_cv_input_pke.txt, rw_cv_input_muon.txt (the generator's own
#                                    functions, plots/rw_derive/framework/<Gen>/ of ff_rw_framework.py), rw_sys_list.txt
#   fakedata/<gen>/<meas>/           cov_input.txt (+ xs_ch.txt, xs_real_bin.txt with a truth binning)
#   fakedata/<gen>/<meas>/val/       TLee_config.txt: model validation, reco-space fake data / GENIE comparison with the FULL-RATE
#                                    covariance (cov_17 + cov_18/19_<pke|muon> + cov_20): chi2 of each channel, of all channels,
#                                    and of the FC and PC blocks alone (as ff_datamc_assess.py and its FC / PC variants)
#   fakedata/<gen>/<meas>/unfold/    TLee_config.txt: the RESPONSE-ONLY covariance for the unfolding (cov_xs.root instead of
#                                    cov_17, cov_rw[_cor]_<pke|muon>, cov_xs_20), written by TLee to file_collapsed_covariance_matrix
#   fakedata/<gen>/<meas>/truth/     cv_input.txt, file_ch.txt: the fake-data sample also as the MC, so that merge_hist_xs gives its
#                                    true signal (vec_signal) for the closure test
#
#   python3 numucc/studies/make_fakedata_configs.py [--out numuCCana/configurations/fakedata]
import argparse, os, shutil, sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.abspath(os.path.join(HERE, '..', '..'))
CONF = os.path.join(TOP, 'numuCCana', 'configurations')
sys.path.insert(0, os.path.join(TOP, 'numuCCana', 'flux_info'))
import flux_constants as FC      # flux constants of xs_real_bin.txt
FLUX = FC.Flux()
FRAMEWORK_RW = os.path.join(HERE, 'forward_folding', 'plots', 'rw_derive', 'framework')
PLOT_H = os.path.join(TOP, 'src', 'PlotTLee_fakedata.h')   # TLee plot settings of the tests (get_fakedata_plot_style)

D = '/exp/uboone/data/users/bbogart/numucc/'
GENIE = [('4b', D + 'checkout_MCC9.10_Run4b_v10_04_07_20_BNB_nu_overlay_retuple_retuple_hist.root',
          D + 'XsFlux/xf_all_MCC9.10_Run4b_v10_04_07_20_BNB_nu_overlay_retuple_retuple_hist.root')]
GENIE += [(p, D + 'checkout_MCC9.10_Run4acd5_v10_04_07_20_BNB_nu_overlay_retuple_retuple_hist_%s.root' % p,
           D + 'XsFlux/xf_all_MCC9.10_Run4acd5_v10_04_07_20_BNB_nu_overlay_retuple_retuple_hist_%s.root' % p) for p in ('4c', '4d', '5')]
V = '/exp/uboone/data/users/bbogart/v08_00_00_98/'
# fake data: file, POT (sum of T_pot pot_tor875, as the framework), the directory of its functions (ff_rw_framework.py)
GENS = {'gibuu': (V + 'checkout_extgen_gibuu_bnb_run4c_reco2_24000_final_redo.root', 2.9130e20, 'GiBUU'),
        'nuwro': (V + 'checkout_extgen_nuwro_bnb_run4c_reco2_small_24000_lfg.root', 1.8463e20, 'NuWro'),
        'neut': (V + 'checkout_extgen_neut_bnb_run4c_reco2_24000_full.root', 3.4819e20, 'NEUT')}
GIBUU = GENS['gibuu'][0]
PERIOD = 4            # one period for the fake data and all GENIE files: the GENIE runs are summed and normalized to the fake-data POT
GEN_RUN = 20          # covariance number of the GiBUU unisim (xf_cov_matrix / xs_cov_matrix -r20)
WEIGHT = 'cv_spline'  # as the studies (no rootino weight; the GiBUU events of the unisim get the same channel weight)
CATS = ['Np', 'PorLNp', 'Trk0p', 'G0p']
ONE = ('KE_muon_new3_5', 1, 0, 100000)   # one bin (the overflow bin stays empty)


def fwd(nb, hi):
    '''reco muon cos(theta) of a channel in the bins of ff_unfold_emu.py --fwd split: its uniform bins (nb from -1 to hi) plus the
    edges 0.8, 0.9, 0.95, 1 (cuts.h muon_costheta_fwd_<nb>_<hi>, bin index + 0.5), so the forward truth bins are resolved'''
    edges = sorted(set([round(-1 + k * (hi + 1) / nb, 6) for k in range(nb + 1)] + [0.8, 0.9, 0.95, 1.0]))
    return ('muon_costheta_fwd_%d_%g' % (nb, hi), len(edges) - 1, 0, len(edges) - 1)

# ---- measurements: truth (cut_file, xs_real_bin: an opendata2 folder or a generated binning), containment pair, reco per channel
# reco: {cat: ((var, nbin, low, high) first containment, (...) second)}; NEW: the framework variables / truth binnings added for
# these studies (cuts.h get_kine_var, get_xs_signal_no)
NEW = {
    'porlnoP_Kp': 'reco: KE of the PorL tagger that put the event in PorLNp, noPandora set, priority LArPID (WireCell range KE of the '
                  'leading primary LArPID proton) > LANTERN, the first with KE > 45 MeV (ff_unfold_kp.porl_ke)',
    'reco_Ksum': 'reco: summed range KE of the primary WireCell protons >= 45 MeV (get_reco_leading_proton loop)',
    'porlnoP_Ksum': 'reco: summed KE of the protons > 45 MeV of the priority PorL tagger (noPandora: LArPID > LANTERN; ff_porlmult.py)',
    'reco_Np_Ksum_bin': 'reco: WireCell proton count block (1 | 2 | >= 3 protons >= 45 MeV) x summed KE, bin index + 0.5 of the blocks '
                        '1p 18 x 25 MeV from 45, 2p 16 x 50 MeV from 90, >= 3p 10 x 100 MeV from 135 (overflow in the last bin of '
                        'each block; ff_unfold_kp npm3s mblk), 44 bins',
    'porlnoP_Np_Ksum_bin': 'reco: the same blocks with the priority PorL tagger (noPandora) multiplicity and summed KE (--porl-mult prio)',
    'reco_Kp_sub45_bin': 'reco: WireCell leading primary proton range KE below the threshold in 3 bins, 0.5: < 25 (incl. no proton), '
                         '1.5: 25-35, 2.5: >= 35 MeV (ff_rw_derive.py Trk0p reco)',
    'cut_file 27': 'truth: 0p | Np in the summed KE of the primary protons >= 45 MeV (edges 70 ... 470, 650, 900; get_xs_signal_no)',
    'cut_file 28': 'truth: 0p | 1p, 2p, > 2p (primary protons >= 45 MeV) x summed KE (1p: Kp edges; 2p: 170 ... 470; > 2p: 270 ... 650)',
}
KP = [70, 95, 120, 145, 170, 220, 270, 345, 470]


def gen_bins(prefix, lo, edges, ovf_width=250.):
    '''xs_real_bin rows (name, flux constant) of a 1D binning: "le.e1" from lo, "le.e(k+1).gt.ek", "gt.en" (constant 43.6722 / MeV
    of width, as the existing Kp binning: 1091.8 for 25 MeV, 10918 for the overflow)'''
    c = 43672.2 / 1000.
    rows = [('%s.le.%g' % (prefix, edges[0]), c * (edges[0] - lo))]
    rows += [('%s.le.%g.gt.%g' % (prefix, b, a), c * (b - a)) for a, b in zip(edges[:-1], edges[1:])]
    rows.append(('%s.gt.%g' % (prefix, edges[-1]), c * ovf_width))
    return rows


TRUTH_GEN = {27: [('numuCC.0p.inside', 43672.2)] + gen_bins('numuCC.Np.inside.Ksum', 45, KP + [650, 900]),
             28: [('numuCC.0p.inside', 43672.2)] + gen_bins('numuCC.1p.inside.Ksum', 45, KP)
                 + gen_bins('numuCC.2p.inside.Ksum', 90, [170, 220, 270, 345, 470]) + gen_bins('numuCC.gt2p.inside.Ksum', 135, [270, 345, 470, 650])}

KE = 'KE_muon_new3_5'
MEAS = [
    # name, cut_file, xs_real_bin source, containment, reco, description
    ('single_0pNp', 7, 'Np_0pNp_unfold', None, {c: (ONE,) for c in CATS}, 'single bins: true 0p / Np, one reco bin per channel'),
    ('KEmuon_1d', 2, 'KEmuon_1d_unfold', ('LFC', 'LPC'),
     {'Np': ((KE, 33, 0, 1650), (KE, 13, 0, 1950)), 'PorLNp': ((KE, 32, 0, 1600), (KE, 13, 0, 1950)),
      'Trk0p': ((KE, 13, 0, 1300), (KE, 13, 0, 1950)), 'G0p': ((KE, 32, 0, 1600), (KE, 13, 0, 1950))}, 'muon energy (Emu)'),
    ('costhetamu_1d', 3, 'costhetamu_1d_unfold', ('LFC', 'LPC'),
     {'Np': (fwd(39, .95),) * 2, 'PorLNp': (fwd(13, .95), fwd(39, .95)),
      'Trk0p': (fwd(9, .8), fwd(19, .9)), 'G0p': (fwd(19, .9),) * 2}, 'muon cos(theta)'),
    ('ptmu_1d', 14, 'ptmu_1d_unfold', ('LFC', 'LPC'),
     {'Np': (('muon_pt', 17, 0, 850), ('muon_pt', 12, 0, 1200)), 'PorLNp': (('muon_pt', 11, 0, 1100), ('muon_pt', 8, 0, 1200)),
      'Trk0p': (('muon_pt', 6, 0, 600), ('muon_pt', 8, 0, 1200)), 'G0p': (('muon_pt', 17, 0, 850), ('muon_pt', 12, 0, 1200))}, 'muon pT'),
    ('plmu_1d', 15, 'plmu_1d_unfold', ('LFC', 'LPC'),
     # 75 MeV reco bins from -525 (edges on the truth edges -150, 0, 75, 150, 300, 450, 1200; the 100 / 150 MeV bins of the
     # opendata2 config were wider than the truth bins 0-75, 75-150), the upper ends of the opendata2 ranges rounded up
     {'Np': (('muon_pl', 30, -525, 1725), ('muon_pl', 34, -525, 2025)), 'PorLNp': (('muon_pl', 27, -525, 1500), ('muon_pl', 33, -525, 1950)),
      'Trk0p': (('muon_pl', 25, -525, 1350), ('muon_pl', 33, -525, 1950)), 'G0p': (('muon_pl', 27, -525, 1500), ('muon_pl', 33, -525, 1950))}, 'muon pL'),
    ('costhetamu_Emu_2d', 12, 'costhetamu_Emu_2d_unfold', ('LFCHFC', 'LPCorHPC'),
     {'Np': (('Emu_costheta_bin_t', 31, 0, 31), ('Emu_costheta_bin', 145, 0, 145)), 'PorLNp': (('Emu_costheta_bin_t', 31, 0, 31),) * 2,
      'Trk0p': ((KE, 13, 0, 1300), (KE, 13, 0, 1950)), 'G0p': (('Emu_costheta_bin_t', 31, 0, 31), (KE, 13, 0, 1950))}, 'muon cos(theta) x Emu'),
    ('plmu_ptmu_2d', 16, 'plmu_ptmu_2d_unfold', ('LFCHFC', 'LPCorHPC'),
     {'Np': (('pl_pt_bin_t', 31, 0, 31), ('pl_pt_bin', 113, 0, 113)), 'PorLNp': (('pl_pt_bin_t', 31, 0, 31), ('pl_pt_bin', 113, 0, 113)),
      'Trk0p': (('muon_pt', 6, 0, 600), ('muon_pt', 8, 0, 1200)), 'G0p': (('pl_pt_bin_t', 31, 0, 31), ('muon_pt', 12, 0, 1200))}, 'muon pL x pT'),
    ('Kp_1d', 9, 'Kp_1d_unfold', ('HFC', 'HPC'),
     {'Np': (('reco_Kp', 18, 45, 495),) * 2, 'PorLNp': (('porlnoP_Kp', 18, 45, 495),) * 2, 'Trk0p': (ONE, ONE), 'G0p': (ONE, ONE)},
     'leading proton KE'),
    ('Ksum_1d', 27, None, ('HFC', 'HPC'),
     {'Np': (('reco_Ksum', 36, 45, 945),) * 2, 'PorLNp': (('porlnoP_Ksum', 36, 45, 945),) * 2, 'Trk0p': (ONE, ONE), 'G0p': (ONE, ONE)},
     'summed proton KE'),
    ('costhetap_1d', 10, 'costhetap_1d_unfold', ('LFCHFC', 'LPCorHPC'),
     {'Np': (('reco_costhetap', 39, -1, .95),) * 2, 'PorLNp': (ONE, ONE), 'Trk0p': (ONE, ONE), 'G0p': (ONE, ONE)}, 'leading proton cos(theta_p)'),
    ('costhetamup_1d', 11, 'costhetamup_1d_unfold', ('LFCHFC', 'LPCorHPC'),
     {'Np': (('reco_costhetamup', 19, -1, .9),) * 2, 'PorLNp': (ONE, ONE), 'Trk0p': (ONE, ONE), 'G0p': (ONE, ONE)}, 'cos(muon, leading proton)'),
    ('costhetap_Kp_2d', 13, 'costhetap_Kp_2d_unfold', ('LFCHFC', 'LPCorHPC'),
     {'Np': (('Kp_costhetap_bin', 94, 0, 94),) * 2, 'PorLNp': (('porlnoP_Kp', 18, 45, 495),) * 2, 'Trk0p': (ONE, ONE), 'G0p': (ONE, ONE)},
     'leading proton KE x cos(theta_p)'),
    ('Kp_costhetamup_2d', 18, 'Kp_costhetamup_2d_unfold', ('LFCHFC', 'LPCorHPC'),
     {'Np': (('Kp_costhetamup_bin', 97, 0, 97),) * 2, 'PorLNp': (('porlnoP_Kp', 18, 45, 495),) * 2, 'Trk0p': (ONE, ONE), 'G0p': (ONE, ONE)},
     'leading proton KE x cos(muon, proton)'),
    ('Np_mult_Ksum_2d', 28, None, ('HFC', 'HPC'),
     {'Np': (('reco_Np_Ksum_bin', 44, 0, 44),) * 2, 'PorLNp': (('porlnoP_Np_Ksum_bin', 44, 0, 44),) * 2, 'Trk0p': (ONE, ONE), 'G0p': (ONE, ONE)},
     'proton multiplicity x summed proton KE'),
    # model validation only: the reco distribution of the data-driven proton-KE function derivation (ff_rw_derive.py)
    ('rwderive_Kp', None, None, ('HFC', 'HPC'),
     {'Np': (('reco_Kp', 18, 45, 495),) * 2, 'PorLNp': (('porlnoP_Kp', 18, 45, 495),) * 2,
      'Trk0p': (('reco_Kp_sub45_bin', 3, 0, 3),) * 2, 'G0p': (ONE, ONE)}, 'reco of the proton-KE function derivation'),
]

# combined validation configurations (val only): two muon distributions and a proton one of the same events, for the conditionally
# constrained tests (muon -> proton, muon -> muon, FC -> PC): name, components (measurement names of MEAS), description
# blockwise unfolding configurations (run_blockwise.py): the measurements (blocks, in this order) and the unfolding variants
BLOCKWISE = [('blockwise_muon', ('KEmuon_1d', 'costhetamu_1d', 'plmu_1d', 'ptmu_1d', 'single_0pNp'),
              'the four single-differential muon measurements and the single-bin 0p / Np one')]
BW_VARIANTS = [('reg', 2, 0.5, 1), ('noreg', 2, 0.5, 0)]   # Wiener-SVD C_type, norm, Wiener filter (0: no regularization)

COMBOS = [('emu_cos_Kp', ('KEmuon_1d', 'costhetamu_1d', 'Kp_1d'), 'muon KE + cos(theta) + leading proton KE'),
          ('emu_cos_Ksum', ('KEmuon_1d', 'costhetamu_1d', 'Ksum_1d'), 'muon KE + cos(theta) + summed proton KE'),
          ('pl_pt_Kp', ('plmu_1d', 'ptmu_1d', 'Kp_1d'), 'muon pL + pT + leading proton KE'),
          ('pl_pt_Ksum', ('plmu_1d', 'ptmu_1d', 'Ksum_1d'), 'muon pL + pT + summed proton KE')]

END_CV = '-1        end        -1        end             end         -1            -1           -1        -1\n'
END_COV = ('End                                     End             -1      -1      -1      -1      -1              -1      -1              -1'
           '              -1              -1      end             -1\n'
           'Name:                                   #Var:           #bin    #start  #end    #obs    #xs_flux        #det    #add_sys        '
           '#same_mc        #cov_sec        #file   #weight         #le\n')


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, 'w').write(text)


def chname(cat, typ, cont):
    return 'numuCC_part_bdt_4chnoP_%s%s%s' % (cat, '_' + typ if typ else '', '_' + cont if cont else '')


def cov_input(m):
    '''cov_input.txt of one measurement (one component)'''
    return cov_input_comps([(m, '')])


def cov_input_comps(comps):
    '''cov_input.txt rows of the components [(measurement, copy index suffix)] (the same events in several distributions: the
    channels of the later components with the copy index "_<n>"), and the obs channels [dict(comp, m, cat, cont, var, nb, lo, hi,
    bins: global bin indices incl. the overflow)]'''
    rows, obs, covch, off = [], [], 0, 0
    for ci, (m, copy) in enumerate(comps):
        name, cut, xsb, conts, reco, desc = m
        for cat in CATS:
            for k, cont in enumerate(conts or (None,)):
                var, nb, lo, hi = reco[cat][k]
                o = len(obs) + 1
                f = lambda n, xs, cv, ft, w: '%-50s %-24s %4d %8g %8g %4d %3d %3d %4d %3d %5d %3d  %-12s 0' % (n + copy, var, nb, lo, hi, o, xs, xs, 0, 0, cv, ft, w)
                rows.append(f(chname(cat, '', cont), 0, 0, 5, 'unity'))
                rows.append(f(chname(cat, 'sig', cont), 1, covch + 1, 2, WEIGHT))
                rows.append(f(chname(cat, 'bck', cont), 1, covch + 2, 2, WEIGHT))
                rows.append('')
                covch += 2
                bins = list(range(off, off + nb + 1))
                # the overflow bin is empty by construction for the one-bin channels and the bin-index variables: left out of the tests
                # (an all-zero row would make the covariance of a constrained test singular)
                empty = (var, nb, lo, hi) == ONE or var.endswith(('_bin', '_bin_t')) or var.startswith('muon_costheta_fwd_')
                obs.append(dict(comp=ci, m=m, cat=cat, cont=cont, var=var, nb=nb, lo=lo, hi=hi, bins=bins, use=bins[:-1] if empty else bins))
                off += nb + 1
    return '\n'.join(rows) + '\n' + END_COV, obs


def ranges(bins):
    '''"a-b,c-d" of a sorted list of global bins'''
    out, s = [], None
    for i, b in enumerate(bins):
        if s is None:
            s = b
        if i + 1 == len(bins) or bins[i + 1] != b + 1:
            out.append('%d-%d' % (s, b) if b > s else '%d' % s)
            s = None
    return ','.join(out)


def test(desc, obs, tgt, sup=(), drop=()):
    '''a TLee test: target / support global bins of the obs channels tgt / sup (predicates on an obs dict), without the bins drop'''
    drop = set(drop)
    tch = [o for o in obs if tgt(o)]
    return dict(desc=desc, chs=tch, target=sorted(b for o in tch for b in o['use'] if b not in drop),
                support=sorted(b for o in obs if sup and sup(o) for b in o['use'] if b not in drop))


def tests_of(m, obs, kind):
    '''the TLee tests of one measurement. val: each channel, all channels, the same in the FC and the PC blocks alone, and the
    FC blocks constraining the PC blocks (all channels, each channel), and the Np channels (Np, PorLNp) constraining the 0p channels
    (Trk0p + G0p, each); unfold: all channels (makes TLee load the flux / XS covariances)'''
    name, cut, xsb, conts, reco, desc = m
    tests = []
    if kind == 'val':
        scopes = [('', lambda k: True)] + ([('%s only' % conts[0], lambda k: k == conts[0]), ('%s only' % conts[1], lambda k: k == conts[1])] if conts else [])
        for sname, sf in scopes:
            for cat in CATS:
                tests.append(test('%s %s %s' % (desc, cat, sname), obs, lambda o: o['cat'] == cat and sf(o['cont'])))
            tests.append(test('%s all channels %s' % (desc, sname), obs, lambda o: sf(o['cont'])))
        if conts:                                     # FC -> PC: different events, nothing dropped
            fc = lambda o: o['cont'] == conts[0]
            tests.append(test('%s %s constrained by %s, all channels' % (desc, conts[1], conts[0]), obs, lambda o: o['cont'] == conts[1], fc))
            for cat in CATS:
                tests.append(test('%s %s constrained by %s, %s' % (desc, conts[1], conts[0], cat), obs,
                                  lambda o: o['cont'] == conts[1] and o['cat'] == cat, fc))
    if kind == 'val':
        tests += tests_np0p(desc, obs)                # also without a containment split (single_0pNp)
    else:
        tests.append(test('%s all channels (loads the response-only covariances for file_collapsed_covariance_matrix.root)' % desc, obs, lambda o: True))
    return tests


NPCH, ZPCH = ('Np', 'PorLNp'), ('Trk0p', 'G0p')


def tests_np0p(desc, obs, sel=lambda o: True):
    '''Np -> 0p: the Np channels (Np, PorLNp; all their blocks) constraining the 0p channels (Trk0p + G0p, then each); different
    events, nothing dropped'''
    sup = lambda o: sel(o) and o['cat'] in NPCH
    return [test('%s %s constrained by Np + PorLNp' % (desc, lab), obs, lambda o, cs=cs: sel(o) and o['cat'] in cs, sup)
            for lab, cs in (('0p channels (Trk0p + G0p)', ZPCH), ('Trk0p', ('Trk0p',)), ('G0p', ('G0p',)))]


def tests_combo(comps, obs):
    '''the TLee tests of a combined configuration (components: two muon distributions, then a proton one, of the same events).
    Same-event block totals are exact linear dependences, removed from the bins of a test: of the second muon distribution one bin
    per block (its totals = the first one's), of the proton distribution one bin per channel (its channel totals = the muon ones)
    -- the middle bin of a muon block, the first bin of the channel's first proton block (never an empty overflow bin)'''
    lab = lambda ci: comps[ci][0][5]
    mid = [o['bins'][o['nb'] // 2] for o in obs if o['comp'] == 1]
    first = [[o for o in obs if o['comp'] == 2 and o['cat'] == c][0]['bins'][0] for c in CATS]
    tests = [test('%s all channels' % lab(ci), obs, lambda o, ci=ci: o['comp'] == ci) for ci in range(3)]
    tests.append(test('%s + %s all channels (support of the constraint, the dependent bins removed)' % (lab(0), lab(1)), obs,
                      lambda o: o['comp'] < 2, drop=mid))
    tests.append(test('%s constrained by %s' % (lab(1), lab(0)), obs, lambda o: o['comp'] == 1, lambda o: o['comp'] == 0, mid))
    sup = lambda o: o['comp'] < 2
    pc = comps[2][0][3]
    for sname, f in [('all channels', lambda o: True)] + [(c, (lambda c: lambda o: o['cat'] == c)(c)) for c in CATS] + \
                    [(k, (lambda k: lambda o: o['cont'] == k)(k)) for k in pc]:
        tests.append(test('%s constrained by %s + %s, %s' % (lab(2), lab(0), lab(1), sname), obs,
                          lambda o, f=f: o['comp'] == 2 and f(o), sup, mid + first))
    for ci in range(3):                               # FC -> PC of each distribution
        cs = comps[ci][0][3]
        tests.append(test('%s %s constrained by %s' % (lab(ci), cs[1], cs[0]), obs, lambda o, ci=ci, cs=cs: o['comp'] == ci and o['cont'] == cs[1],
                          lambda o, ci=ci, cs=cs: o['comp'] == ci and o['cont'] == cs[0]))
    for ci in range(3):                               # Np -> 0p of each distribution
        tests += tests_np0p(lab(ci), obs, lambda o, ci=ci: o['comp'] == ci)
    return tests


def tlee_config_tests(title, nobs, tests, kind, index0):
    '''TLee_config.txt: the global row, the tests, the XsFlux row and the "Cov" rows of G + P + M'''
    L = ['# fakedata %s, %s (make_fakedata_configs.py)' % (title, kind), '#', '# channels_observation flag_lookelsewhere',
         '  %d 0' % nobs, '#', '# run index support target xsflux det add mcstat mcstatcor  (no detector / dirt systematics: fake data)']
    for i, t in enumerate(tests):
        L += ['# ' + t['desc'].strip(), '  1 %d %s %s 1 0 0 1 1' % (index0 + i, ranges(t['support']) if t['support'] else 'none', ranges(t['target']))]
    L += ['#', '# flux / XS files: the GENIE XS knobs only (cov_17), as the studies (no flux or reinteraction uncertainty)', 'XsFlux 17']
    L += ['#', '# covariance G + P + M (TLee::extra_cov, part of the flux / XS systematics; Cov on file matrix replace_index label)']
    if kind == 'val':
        L += ['Cov  1  cov_18_pke.root   frac_cov_xf_mat_18  0  Proton_KE_uncor',
              'Cov  1  cov_19_pke.root   frac_cov_xf_mat_19  0  Proton_KE_cor',
              'Cov  1  cov_18_muon.root  frac_cov_xf_mat_18  0  Muon_cos_Emu_uncor',
              'Cov  1  cov_19_muon.root  frac_cov_xf_mat_19  0  Muon_cos_Emu_cor',
              'Cov  1  cov_%d.root       frac_cov_xf_mat_%d  0  GiBUU_unisim' % (GEN_RUN, GEN_RUN)]
    else:
        L += ['Cov  1  cov_xs.root          frac_cov_xf_mat_17  17  XS',
              'Cov  1  cov_rw_pke.root      frac_cov_xf_mat_18  0   Proton_KE_uncor',
              'Cov  1  cov_rw_cor_pke.root  frac_cov_xf_mat_19  0   Proton_KE_cor',
              'Cov  1  cov_rw_muon.root     frac_cov_xf_mat_18  0   Muon_cos_Emu_uncor',
              'Cov  1  cov_rw_cor_muon.root frac_cov_xf_mat_19  0   Muon_cos_Emu_cor',
              'Cov  1  cov_xs_%d.root       frac_cov_xf_mat_%d  0   GiBUU_unisim' % (GEN_RUN, GEN_RUN)]
    return '\n'.join(L) + '\nEnd\n'


def tlee_config(m, obs, kind, index0):
    return tlee_config_tests(m[0], len(obs), tests_of(m, obs, kind), kind, index0)


# x-axis titles of the reco variables (TLee plots); one-bin and labelled variables get bin labels instead of an axis
TITLE = {'KE_muon_new3_5': 'Reco muon KE (MeV)', 'muon_costheta': 'Reco cos#theta_{#mu}', 'muon_pt': 'Reco p_{T}^{#mu} (MeV)',
         'muon_pl': 'Reco p_{L}^{#mu} (MeV)', 'Emu_costheta_bin_t': 'Reco cos#theta_{#mu} #times E_{#mu} bin',
         'Emu_costheta_bin': 'Reco cos#theta_{#mu} #times E_{#mu} bin', 'pl_pt_bin_t': 'Reco p_{L} #times p_{T} bin',
         'pl_pt_bin': 'Reco p_{L} #times p_{T} bin', 'reco_Kp': 'Reco leading proton KE (MeV)', 'porlnoP_Kp': 'Reco PorL proton KE (MeV)',
         'reco_Ksum': 'Reco summed proton KE (MeV)', 'porlnoP_Ksum': 'Reco summed PorL proton KE (MeV)',
         'reco_costhetap': 'Reco cos#theta_{p}', 'reco_costhetamup': 'Reco cos#theta_{#mu p}',
         'Kp_costhetap_bin': 'Reco cos#theta_{p} #times K_{p} bin', 'Kp_costhetamup_bin': 'Reco K_{p} #times cos#theta_{#mu p} bin',
         'reco_Np_Ksum_bin': 'Reco N_{p} #times #SigmaK_{p} bin', 'porlnoP_Np_Ksum_bin': 'Reco PorL N_{p} #times #SigmaK_{p} bin',
         'reco_Kp_sub45_bin': 'Reco leading proton KE (MeV)'}
BIN_LABELS = {'reco_Kp_sub45_bin': '<25,25-35,35-45,ovf'}
CATLAB = {'Np': 'Np', 'PorLNp': 'PorL', 'Trk0p': 'Trk0p', 'G0p': 'G0p'}
COMPLAB = {'KEmuon_1d': 'E_{#mu}', 'costhetamu_1d': 'cos#theta_{#mu}', 'plmu_1d': 'p_{L}', 'ptmu_1d': 'p_{T}', 'Kp_1d': 'K_{p}', 'Ksum_1d': '#SigmaK_{p}'}


def plot_styles_tests(title, tests, kind, index0, multi=False):
    '''C++ cases of get_fakedata_plot_style (src/PlotTLee_fakedata.h): one x-axis segment per target channel (the reco variable
    from value low to high, the overflow bin after it; categories for one-bin channels; the bin index where bins were removed);
    multi: the distribution in the segment labels'''
    out = []
    for i, t in enumerate(tests):
        segs, titles, start = [], [], 0
        tg = set(t['target'])
        for o in t['chs']:
            kept = [b for b in o['use'] if b in tg]
            if not kept:                              # every bin of the channel removed (fixed by the support)
                continue
            var, nbin, lo, hi = o['var'], o['nb'], o['lo'], o['hi']
            lab = (COMPLAB.get(o['m'][0], o['m'][0]) + ' ' if multi else '') + CATLAB[o['cat']] + (' ' + o['cont'] if o['cont'] else '')
            if len(kept) < len(o['use']):             # bins removed: the bin index
                segs.append('{%d, %d, 0, %d, "%s"}' % (start, start + len(kept), len(kept), lab))
            elif (var, nbin, lo, hi) == ONE or var in BIN_LABELS:
                bl = 'all' if (var, nbin, lo, hi) == ONE else BIN_LABELS[var]
                segs.append('{%d, %d, 0, 1, "%s", "%s"}' % (start, start + len(kept) - 1, lab, bl))
                if var in TITLE and (var, nbin, lo, hi) != ONE:
                    titles.append(TITLE[var])
            else:                                     # the overflow bin after the axis (if kept)
                segs.append('{%d, %d, %g, %g, "%s"}' % (start, start + nbin, lo, hi, lab))
                # the forward-split cos(theta) bins (fwd): bin index of non-uniform bins
                titles.append(TITLE[var] if var in TITLE else 'Reco cos#theta_{#mu} bin (forward split)')
            start += len(kept)
        ttl = titles[0] if titles and len(set(titles)) == 1 else 'Reco variable of each channel' if titles else 'Reco channel'
        out.append('  case %d:   // fakedata %s %s\n\tstyle.title_axis_user = "%s";\n\tstyle.description = "%s";\n'
                   '\tstyle.segment_divisions = 505;\n\tstyle.segments = { %s };\n\treturn true;'
                   % (index0 + i, title, kind, ttl, t['desc'].strip().split(' (loads')[0].split(' (support')[0], ', '.join(segs)))
    return out


def plot_styles(m, obs, kind, index0):
    return plot_styles_tests(m[0], tests_of(m, obs, kind), kind, index0)


POT_FLUX0 = 5e19      # the POT of the flux constants of the opendata2 xs_real_bin.txt files and of TRUTH_GEN (flux_constants.py default)


def xs_real_bin(m, pot):
    '''the xs_real_bin.txt of a measurement with the flux constants at the fake-data POT: the framework scales the signal to the
    data POT (fill_pred_R_signal) before dividing by the constant. Bin names flux_constants.py can parse are recomputed with
    --pot; the others (summed proton KE) are the 5e19 constants scaled by pot / 5e19 (the constants are linear in the POT)'''
    name, cut, xsb, conts, reco, desc = m
    if xsb:
        text = open(os.path.join(CONF, 'opendata2', xsb, 'xs_real_bin.txt')).read()
    else:
        rows = ['%-7d %-5d %-90s %-15.6g 0.022  0.011' % (i + 1, cut, n, c) for i, (n, c) in enumerate(TRUTH_GEN[cut])]
        text = '\n'.join(rows) + '\n-1      -1    End\n#bin    #cut_file  #cut  #flux_constant  #pot_err  #target_err\n'
    lines = text.split('\n')
    rows = [(i, l.split()) for i, l in enumerate(lines) if l.split() and not l.lstrip().startswith('#')]
    rows = rows[:next((k for k, (i, t) in enumerate(rows) if t[0] == '-1'), len(rows))]
    try:
        cs = [c for c, _ in FC.constants([t[2] for i, t in rows], FLUX, pot, 8.)]
    except ValueError:
        cs = [float(t[3]) * pot / POT_FLUX0 for i, t in rows]
    for (i, t), c in zip(rows, cs):
        t[3] = '%.6g' % c
        lines[i] = '%-6s  %-4s  %-90s  %-14s  %s  %s' % tuple(t[:6])
    return '\n'.join(lines)


def cv_rows(gen, truth=False):
    f, pot, _ = GENS[gen]
    rows = ['5    BNB         %d  %s  ./hist_rootfiles/fakedata_%s.root  %.4e  1  0  %d' % (PERIOD, f, gen, pot, PERIOD)]
    if truth:   # the same sample as the MC (another path string of the same file: the input maps are keyed by the file name)
        g = f.replace(V, V + './')
        rows.append('2    nu_overlay  %d  %s  ./hist_rootfiles/fakedata_%s_as_mc.root  0  2  0  %d' % (PERIOD, g, gen, PERIOD))
        files = [f, g]
    else:
        rows += ['2    nu_overlay  %d  %s  ./hist_rootfiles/genie_%s.root  0  %d  0  %d' % (PERIOD, c, p, i + 2, PERIOD) for i, (p, c, x) in enumerate(GENIE)]
        files = [f] + [c for p, c, x in GENIE]
    return '\n'.join(rows) + '\n' + END_CV, ''.join('%s all\n' % x for x in files) + 'end end\n'


def combo_comps(comps):
    '''the components [(measurement, copy index)] of a combined configuration: the first without, then _2, _3'''
    by = dict((m[0], m) for m in MEAS)
    return [(by[n], '' if i == 0 else '_%d' % (i + 1)) for i, n in enumerate(comps)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default=os.path.join(CONF, 'fakedata'))
    a = ap.parse_args()
    out = a.out
    # ---- common level
    write(os.path.join(out, 'xf_file_ch.txt'), ''.join('%s all\n' % x for p, c, x in GENIE) + '%s all\nend end\n' % GIBUU)
    write(os.path.join(out, 'gen_unisim_input.txt'), '# alternative samples of generator unisim %d (GiBUU)\n%s\nend\n' % (GEN_RUN, GIBUU))
    for gen, (f, pot, rwdir) in GENS.items():
        g = os.path.join(out, gen)
        cv, fc = cv_rows(gen)
        write(os.path.join(g, 'cv_input.txt'), cv)
        write(os.path.join(g, 'file_ch.txt'), fc)
        # XS weights: the all-knob files, summed and normalized to the fake-data POT (one #norm_period)
        write(os.path.join(g, 'xf_input.txt'), ''.join('2    nu_overlay  0   %s  auto  0  %d  %.4e  %d\n' % (x, i + 1, pot, PERIOD)
                                                         for i, (p, c, x) in enumerate(GENIE)) + END_CV)
        # GiBUU unisim: the GENIE all-knob files replaced by GiBUU (own #norm_period 99), both at the fake-data POT
        rows = ['2    nu_overlay  %d  %s  ./hist_rootfiles/XsFlux/cov_%d.root  0  %d  %.4e  %d' % (GEN_RUN, x, GEN_RUN, i + 1, pot, PERIOD)
                for i, (p, c, x) in enumerate(GENIE)]
        rows.append('2    nu_overlay  %d  %s  ./hist_rootfiles/XsFlux/cov_%d.root  0  %d  %.4e  99' % (GEN_RUN, GIBUU, GEN_RUN, len(GENIE) + 1, pot))
        write(os.path.join(g, 'gen_sys_input.txt'), '\n'.join(rows) + '\n' + END_CV)
        for kind in ('pke', 'muon'):
            shutil.copyfile(os.path.join(FRAMEWORK_RW, rwdir, 'rw_cv_input_%s.txt' % kind), os.path.join(g, 'rw_cv_input_%s.txt' % kind))
        shutil.copyfile(os.path.join(FRAMEWORK_RW, rwdir, 'rw_sys_list.txt'), os.path.join(g, 'rw_sys_list.txt'))
        # ---- measurements
        for k, m in enumerate(MEAS):
            name, cut, xsb, conts, reco, desc = m
            md = os.path.join(g, name)
            text, obs = cov_input(m)
            write(os.path.join(md, 'cov_input.txt'), text)
            write(os.path.join(md, 'val', 'TLee_config.txt'), tlee_config(m, obs, 'val', 90000 + 100 * k))
            if cut is None:
                continue
            write(os.path.join(md, 'xs_ch.txt'), ''.join('%s\n' % chname(c, 'sig', cont) for c in CATS for cont in (conts or (None,))) + 'End\n')
            write(os.path.join(md, 'xs_real_bin.txt'), xs_real_bin(m, GENS[gen][1]))
            write(os.path.join(md, 'unfold', 'TLee_config.txt'), tlee_config(m, obs, 'unfold', 95000 + 100 * k))
            cvt, fct = cv_rows(gen, truth=True)
            write(os.path.join(md, 'truth', 'cv_input.txt'), cvt)
            write(os.path.join(md, 'truth', 'file_ch.txt'), fct)
        # ---- blockwise unfolding configurations: blockwise.txt (run_blockwise.py writes their cov_input.txt)
        for name, comps, desc in BLOCKWISE:
            L = ['# %s, blockwise unfolding of %s (make_fakedata_configs.py; run_blockwise.py --base fakedata --blockwise %s/%s)' % (gen, desc, gen, name),
                 '# meas <measurement configuration> truth <truth configuration>: the blocks, in this order']
            L += ['meas %s/%s/unfold truth %s/%s/truth' % (gen, c, gen, c) for c in comps]
            L += ['# unfold <name> <C_type> <norm> <Wiener filter: 1 regularized, 0 not>']
            L += ['unfold %s %d %g %d' % v for v in BW_VARIANTS]
            write(os.path.join(g, name, 'blockwise.txt'), '\n'.join(L) + '\n')
        # ---- combined validation configurations (several distributions of the same events)
        for j, (name, comps, desc) in enumerate(COMBOS):
            cm = combo_comps(comps)
            text, obs = cov_input_comps(cm)
            write(os.path.join(g, name, 'cov_input.txt'), text)
            write(os.path.join(g, name, 'val', 'TLee_config.txt'),
                  tlee_config_tests('%s (%s)' % (name, desc), len(obs), tests_combo(cm, obs), 'val', 90000 + 100 * (len(MEAS) + j)))
    # plot settings of the TLee tests (the same for every generator: the indices depend on the measurement only)
    cases = []
    for k, m in enumerate(MEAS):
        text, obs = cov_input(m)
        cases += plot_styles(m, obs, 'val', 90000 + 100 * k)
        if m[1] is not None:
            cases += plot_styles(m, obs, 'unfold', 95000 + 100 * k)
    for j, (name, comps, desc) in enumerate(COMBOS):
        cm = combo_comps(comps)
        text, obs = cov_input_comps(cm)
        cases += plot_styles_tests(name, tests_combo(cm, obs), 'val', 90000 + 100 * (len(MEAS) + j), multi=True)
    write(PLOT_H, '// Plot settings of the fake-data tests (numuCCana/configurations/fakedata/<gen>/<meas>/{val,unfold}/TLee_config.txt), by\n'
          '// test index: the x axis of the target bins (one segment per target channel) and a description of the test. Generated by\n'
          '// numucc/studies/make_fakedata_configs.py, do not edit by hand. Included by src/PlotTLee.h (Get_GoF_plot_style).\n\n'
          'static bool get_fakedata_plot_style(int index, TLeeGoFPlotStyle& style)\n{\n  switch( index ) {\n'
          + '\n'.join(cases) + '\n  default:\n\treturn false;\n  }\n}\n')
    print('written', PLOT_H)
    used = set(v[0] for m in MEAS for r in m[4].values() for v in r) | set('cut_file %d' % m[1] for m in MEAS if m[1])
    print('written', out)
    print('framework variables / truth binnings added for these studies (cuts.h):')
    for k, v in NEW.items():
        if k in used:
            print('  %-20s %s' % (k, v))


if __name__ == '__main__':
    main()
