"""
Reproduce Fig. 3 of Higgins & Schrag (2015, EPSL): four alternative scenarios
for the Cenozoic rise in seawater Mg/Ca, and check them against the original
MATLAB code and the curves in the published figure.

    python plot_fig3.py            -> fig3_reproduction.png + printed comparison

Solid coloured lines are the corrected model (published=False). The only
visible correction is the dolomite fractionation (ep26dol 1 -> 2); the thin
line in the top panel shows the dolomite run as published (ep26dol = 1).

Reference files in ../validation:
    matlab_fig3_<scenario>_RelTol1e-8.csv   original MATLAB code, tight tolerances
    fig3_traced.json                        curves sampled from the published Fig. 3
"""
import json
import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from hs2015_boxmodel import run_model
from plot_fig5 import load_csv, load_data

HERE = os.path.dirname(os.path.abspath(__file__))
VAL = os.path.join(HERE, '..', 'validation')
RED, BLUE, MUTED, INK = '#d03b2f', '#2a78d6', '#8a897f', '#1f1f1e'

# scenario -> (line style as in the paper, label, key prefix in fig3_traced.json)
STYLE = {
    'dolomite': (dict(color=RED, ls='--'), '1) decline in dolomitization', 'dol(red dash)'),
    'carbonate_weathering': (dict(color=RED, ls='-'), '2) more Mg-carbonate weathering', 'carbW(red solid)'),
    'marine_clays': (dict(color=BLUE, ls='--'), '3) smaller Mg sink in marine clays', 'clay(blue dash)'),
    'silicate_MgCa': (dict(color=BLUE, ls='-'), '4) higher Mg/Ca of silicate weathering', 'silMgCa(blue solid)'),
}


def at(out, key, ages):
    return [float(np.interp(a, out['age_Ma'][::-1], out[key][::-1])) for a in ages]


def main():
    traced = json.load(open(os.path.join(VAL, 'fig3_traced.json')))
    ages = [74, 60, 50, 40, 30, 20, 10, 1]
    runs = {sc: run_model(sc) for sc in STYLE}
    pub = {sc: run_model(sc, published=True) for sc in STYLE}

    print("Python (published=True) vs original MATLAB code (RelTol 1e-8), max difference over 0-75 Ma:")
    for sc in STYLE:
        fn = os.path.join(VAL, f'matlab_fig3_{sc}_RelTol1e-8.csv')
        if not os.path.exists(fn):
            print(f"   {sc:22s} (no MATLAB reference file)")
            continue
        ml = load_csv(fn)
        o = pub[sc]
        ref = lambda k: np.interp(o['age_Ma'][::-1], ml['age_Ma'][::-1], ml[k][::-1])[::-1]
        rel = lambda k: 100 * np.max(np.abs(o[k] - ref(k)) / np.abs(ref(k)))
        print(f"   {sc:22s} Mg {rel('Mg_mM'):.4f}%  Ca {rel('Ca_mM'):.4f}%  Mg/Ca {rel('MgCa'):.4f}%  "
              f"d26Mg {np.max(np.abs(o['d26Mg_foram'] - ref('d26Mg_foram'))):.4f} per mil")

    print("\nCorrected model vs curves in the published Fig. 3 (ages " + ", ".join(map(str, ages)) + " Ma):")
    for sc, (_, lab, pre) in STYLE.items():
        print(f"  {lab}")
        for var, pn in [('Mg_mM', 'Mg'), ('MgCa', 'MgCa'), ('d26Mg_foram', 'd26')]:
            x, y = traced[f"{pre}|{pn}"]
            m = at(runs[sc], var, ages)
            p = [float(np.interp(a, x, y)) for a in ages]
            rms = np.sqrt(np.mean((np.array(m) - np.array(p)) ** 2))
            print(f"     {pn:5s} rms {rms:5.2f}   model " + " ".join(f"{v:6.2f}" for v in m)
                  + "\n                 paper " + " ".join(f"{v:6.2f}" for v in p))

    # ---- figure ---------------------------------------------------------
    data = load_data()
    fig, ax = plt.subplots(5, 1, figsize=(7.0, 11), sharex=True,
                           gridspec_kw=dict(hspace=0.12, height_ratios=[1.4, 1, 1, 1, 1]))
    tr_kw = dict(color=MUTED, lw=5, alpha=0.3, solid_capstyle='round')

    ax[0].plot(data['age'], data['d26'], 'o', ms=4, mfc='none', mec=MUTED, mew=0.8, label='data')
    ax[2].plot(data['fi_age'], data['fi_mg'], 'o', ms=5, color=MUTED, label='fluid inclusions')
    first = True
    for sc, (sty, lab, pre) in STYLE.items():
        o = runs[sc]
        for i, (var, pn) in enumerate([('d26Mg_foram', 'd26'), ('MgCa', 'MgCa'), ('Mg_mM', 'Mg')]):
            x, y = traced[f"{pre}|{pn}"]
            ax[i].plot(x, y, **tr_kw, label='published Fig. 3 (traced)' if (first and i == 0) else None)
            ax[i].plot(o['age_Ma'], o[var], lw=2, **sty, label=lab if i == 0 else None)
        first = False
    ax[0].plot(pub['dolomite']['age_Ma'], pub['dolomite']['d26Mg_foram'], color=RED, lw=0.8, ls=':',
               label='1) as published (ep26dol = 1)')
    ax[0].set_ylim(-5.2, -3.3)
    ax[0].set_ylabel('δ²⁶Mg carbonate (‰)\n(seawater − 3.85)')
    ax[0].legend(fontsize=7, frameon=False, loc='upper left', ncol=2)
    ax[1].set_ylabel('Mg/Ca seawater'); ax[1].set_ylim(0, 6)
    ax[2].set_ylabel('[Mg] seawater (mM)'); ax[2].set_ylim(20, 60)

    a = ax[3]
    for key, sc in [('dol(red dash)|F1', 'dolomite'), ('carbW(red solid)|F1', 'carbonate_weathering')]:
        a.plot(*traced[key], **tr_kw)
    a.plot(runs['dolomite']['age_Ma'], runs['dolomite']['F_dol_Mg'], color=RED, ls='--', lw=2, label='F dolomite (1)')
    a.plot(runs['carbonate_weathering']['age_Ma'], runs['carbonate_weathering']['F_carbW_Mg'], color=RED, lw=2,
           label='F carbonate weathering (2)')
    a.set_ylabel('Mg flux (Tmol/yr)'); a.set_ylim(0, 5)
    a.legend(fontsize=7, frameon=False, loc='upper left')

    a = ax[4]
    for key in ['clay(blue dash)|F2', 'silMgCa(blue solid)|F2']:
        a.plot(*traced[key], **tr_kw)
    c = runs['marine_clays']
    a.plot(c['age_Ma'], c['F_HT'] + c['F_LT'], color=BLUE, ls='--', lw=2, label='F clays, high-T + low-T (3)')
    a.plot(runs['silicate_MgCa']['age_Ma'], runs['silicate_MgCa']['F_silW_Mg'], color=BLUE, lw=2,
           label='F silicate weathering (4)')
    a.set_ylabel('Mg flux (Tmol/yr)'); a.set_ylim(0, 6)
    a.legend(fontsize=7, frameon=False, loc='upper right')

    for a in ax:
        a.spines[['top', 'right']].set_visible(False)
        a.tick_params(labelsize=8)
        a.grid(axis='y', color='#e6e5df', lw=0.6)
    ax[-1].set_xlim(80, 0)
    ax[-1].set_xlabel('Age (Ma)')
    fig.suptitle('Higgins & Schrag (2015) Fig. 3 — alternative scenarios, reproduced', fontsize=11, y=0.915)
    fn = os.path.join(HERE, 'fig3_reproduction.png')
    fig.savefig(fn, dpi=160, bbox_inches='tight')
    print(f"\nwrote {fn}")


if __name__ == '__main__':
    main()
