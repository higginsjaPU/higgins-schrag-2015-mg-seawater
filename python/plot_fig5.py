"""
Reproduce Fig. 5 of Higgins & Schrag (2015, EPSL) with the Python port and
compare it with (a) the original MATLAB code and (b) the curves in the
published figure. The MATLAB comparison uses published=True (the code exactly
as used for the paper). The comparison with the drawn curves is printed for
both the published and the corrected code; the corrected d26Mg and Mg/Ca
(published=False: clay-isotope fix, Sr fix, Table 1 clay fractionation) are
drawn as well.

    python plot_fig5.py            -> fig5_reproduction.png + printed comparison

Reference files in ../validation:
    matlab_bestcase_RelTol1e-8.csv   original MATLAB code, run with tight tolerances
    matlab_bestcase_default_tol.csv  original MATLAB code as written (ode15s defaults)
    fig5_traced.json                 curves sampled from the vector paths of the
                                     published Fig. 5 (EPSL figure file, Dec 2014)
"""
import csv
import json
import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from hs2015_boxmodel import run_model

HERE = os.path.dirname(os.path.abspath(__file__))
VAL = os.path.join(HERE, '..', 'validation')
BLUE, ORANGE, AQUA, INK, MUTED = '#2a78d6', '#eb6834', '#1baf7a', '#1f1f1e', '#8a897f'


def load_csv(path):
    rows = list(csv.DictReader(open(path)))
    return {k: np.array([complex(r[k].replace('i', 'j')).real for r in rows]) for k in rows[0]}


def load_data():
    d = np.loadtxt(os.path.join(HERE, 'data_cenod26.csv'), delimiter=',', comments='#', skiprows=3)
    return dict(age=d[:, 0], d26=d[:, 1],
                fi_age=d[d[:, 5] > 0, 4], fi_mg=d[d[:, 5] > 0, 5],
                age2=d[d[:, 7] < 0, 8], d26_2=d[d[:, 7] < 0, 7])


def main():
    out = run_model('best', published=True)
    fix = run_model('best')
    # the MATLAB plot behind Fig. 5 computed the high-T flux with 3e13 kg/yr, the model used 2.75e13
    out['F_HT_plotted'] = out['F_HT'] * 3 / 2.75
    ml = load_csv(os.path.join(VAL, 'matlab_bestcase_RelTol1e-8.csv'))
    ml_def = load_csv(os.path.join(VAL, 'matlab_bestcase_default_tol.csv'))
    traced = json.load(open(os.path.join(VAL, 'fig5_traced.json')))
    data = load_data()
    tr = lambda key: traced[key]
    TK = {'d26': 'd26|(0.22, 0.38, 0.68)|[] 0', 'MgCa': 'MgCa|(0.22, 0.38, 0.68)|[] 0',
          'Mg': 'Mg|(0.22, 0.38, 0.68)|[] 0', 'carbW': 'F1|(0.74, 0.12, 0.15)|[] 0',
          'dol': 'F1|(0.74, 0.12, 0.15)|[ 8 8 ] 0', 'sil': 'F2|(0.22, 0.38, 0.68)|[] 0',
          'LT': 'F2|(0.14, 0.12, 0.13)|[] 0', 'HT': 'F2|(0.14, 0.12, 0.13)|[ 8 8 ] 0'}

    # ---- numerical comparison: Python vs MATLAB (tight tolerance) ----------
    print("Python port (published=True) vs original MATLAB code (RelTol 1e-8), max relative difference, 0-75 Ma:")
    a_py = out['age_Ma']
    for k_py, k_ml in [('Mg_mM', 'Mg_mM'), ('Ca_mM', 'Ca_mM'), ('MgCa', 'MgCa'),
                       ('T_C', 'T_C'), ('pCO2_ppm', 'pCO2_ppm')]:
        ref = np.interp(a_py[::-1], ml['age_Ma'][::-1], ml[k_ml][::-1])[::-1]
        print(f"   {k_py:9s} {100 * np.max(np.abs(out[k_py] - ref) / np.abs(ref)):.4f} %")
    ref = np.interp(a_py[::-1], ml['age_Ma'][::-1], ml['d26Mg_foram'][::-1])[::-1]
    print(f"   d26Mg     {np.max(np.abs(out['d26Mg_foram'] - ref)):.4f} per mil (absolute)")

    print("\nModel (as published) vs curves in the published Fig. 5 (75 / 50 / 25 / 1 Ma):")
    ages = [75, 50, 25, 1]
    for lab, k, key in [('[Mg] mM', 'Mg_mM', 'Mg'), ('Mg/Ca', 'MgCa', 'MgCa'),
                        ('d26Mg foram', 'd26Mg_foram', 'd26'), ('F_sil-W Mg', 'F_silW_Mg', 'sil'),
                        ('F_clay low-T', 'F_LT', 'LT'), ('F_clay high-T', 'F_HT_plotted', 'HT'),
                        ('F_dol', 'F_dol_Mg', 'dol'), ('F_carb-W Mg', 'F_carbW_Mg', 'carbW')]:
        x, y = tr(TK[key])
        m = [np.interp(q, a_py[::-1], out[k][::-1]) for q in ages]
        p = [np.interp(q, x, y) for q in ages]
        print(f"   {lab:14s} model " + " ".join(f"{v:6.2f}" for v in m) +
              "   paper " + " ".join(f"{v:6.2f}" for v in p))

    print("\nCorrected model vs the drawn curves; rms and max over the traced points, 1-74 Ma:")
    for lab, k, key in [('Mg/Ca', 'MgCa', 'MgCa'), ('d26Mg foram', 'd26Mg_foram', 'd26'), ('[Mg] mM', 'Mg_mM', 'Mg')]:
        x, y = (np.array(v) for v in tr(TK[key]))
        sel = (x >= 1) & (x <= 74)
        for name, o in [('as published', out), ('corrected', fix)]:
            d = np.interp(x[sel], o['age_Ma'][::-1], o[k][::-1]) - y[sel]
            print(f"   {lab:12s} {name:13s} rms {np.sqrt(np.mean(d ** 2)):6.3f}  max {np.max(np.abs(d)):6.3f}")
    i0 = int(np.argmin(np.abs(a_py)))
    print(f"   present day: Mg/Ca {out['MgCa'][i0]:.2f} (published) {fix['MgCa'][i0]:.2f} (corrected); "
          f"Ca {out['Ca_mM'][i0]:.2f} / {fix['Ca_mM'][i0]:.2f} mM")

    # ---- figure ---------------------------------------------------------
    fig, ax = plt.subplots(5, 1, figsize=(7.0, 11), sharex=True,
                           gridspec_kw=dict(hspace=0.12, height_ratios=[1.4, 1, 1, 1, 1]))
    kw_py = dict(color=BLUE, lw=2.0, label='Python port (as published)')
    kw_ml = dict(color=INK, lw=1.2, ls=(0, (1, 1.5)), label='MATLAB original (RelTol 1e-8)')
    kw_mld = dict(color=ORANGE, lw=1.0, ls='--', label='MATLAB original (default tolerances)')
    kw_tr = dict(color=MUTED, lw=5, alpha=0.35, solid_capstyle='round', label='published Fig. 5 (traced)')

    def trace(a, key, **extra):
        x, y = tr(TK[key])
        style = {**kw_tr, **extra}
        if key != 'd26':
            style['label'] = None
        a.plot(x, y, **style)

    a = ax[0]
    trace(a, 'd26')
    a.plot(data['age'], data['d26'], 'o', ms=4, mfc='none', mec=MUTED, mew=0.8, label='data (cenod26.mat)')
    a.plot(data['age2'], data['d26_2'], 's', ms=4, mfc=MUTED, mec=MUTED, mew=0.0)
    a.plot(a_py, out['d26Mg_foram'], **kw_py)
    a.plot(ml['age_Ma'], ml['d26Mg_foram'], **kw_ml)
    a.plot(ml_def['age_Ma'], ml_def['d26Mg_sw'] - 3.85, **kw_mld)
    a.plot(fix['age_Ma'], fix['d26Mg_foram'], color=AQUA, lw=1.5, label='Python, corrected (fixes 1, 2; ε clay −0.7)')
    a.set_ylim(-5.2, -3.5)
    a.set_ylabel('δ²⁶Mg carbonate (‰)\n(seawater − 3.85)')
    a.legend(fontsize=7.5, frameon=False, loc='upper left', ncol=2)

    a = ax[1]
    trace(a, 'MgCa')
    a.plot(a_py, out['MgCa'], **kw_py)
    a.plot(ml['age_Ma'], ml['MgCa'], **kw_ml)
    a.plot(ml_def['age_Ma'], ml_def['MgCa'], **kw_mld)
    a.plot(fix['age_Ma'], fix['MgCa'], color=AQUA, lw=1.5, label='Python, corrected')
    a.legend(fontsize=7.5, frameon=False, loc='upper left')
    a.set_ylabel('Mg/Ca seawater'); a.set_ylim(0, 6)

    a = ax[2]
    trace(a, 'Mg')
    a.plot(data['fi_age'], data['fi_mg'], 'o', ms=5, color=MUTED, label='fluid inclusions')
    a.plot(a_py, out['Mg_mM'], **kw_py)
    a.plot(ml['age_Ma'], ml['Mg_mM'], **kw_ml)
    a.plot(ml_def['age_Ma'], ml_def['Mg_mM'], **kw_mld)
    a.set_ylabel('[Mg] seawater (mM)'); a.set_ylim(20, 60)

    a = ax[3]
    trace(a, 'carbW'); trace(a, 'dol')
    a.plot(a_py, out['F_carbW_Mg'], color=ORANGE, lw=2, label='carbonate weathering')
    a.plot(a_py, out['F_dol_Mg'], color=ORANGE, lw=2, ls='--', label='dolomitization')
    a.set_ylabel('Mg flux (Tmol/yr)'); a.set_ylim(0, 5)
    a.legend(fontsize=7.5, frameon=False, loc='upper left')

    a = ax[4]
    trace(a, 'sil'); trace(a, 'LT'); trace(a, 'HT')
    a.plot(a_py, out['F_silW_Mg'], color=BLUE, lw=2, label='silicate weathering')
    a.plot(a_py, out['F_LT'], color=INK, lw=2, label='clays, low-T')
    a.plot(a_py, out['F_HT_plotted'], color=INK, lw=2, ls='--', label='clays, high-T')
    a.set_ylabel('Mg flux (Tmol/yr)'); a.set_ylim(0, 5)
    a.legend(fontsize=7.5, frameon=False, loc='upper right')

    for a in ax:
        a.spines[['top', 'right']].set_visible(False)
        a.tick_params(labelsize=8)
        a.grid(axis='y', color='#e6e5df', lw=0.6)
    ax[-1].set_xlim(80, 0)
    ax[-1].set_xlabel('Age (Ma)')
    fig.suptitle('Higgins & Schrag (2015) Fig. 5 — preferred scenario, reproduced', fontsize=11, y=0.915)
    fn = os.path.join(HERE, 'fig5_reproduction.png')
    fig.savefig(fn, dpi=160, bbox_inches='tight')
    print(f"\nwrote {fn}")


if __name__ == '__main__':
    main()
