# Details behind the README

The full record of how the model was built and checked. The README summarises it.

## Scope

This repository holds the **box model of the global carbon, alkalinity, Ca and Mg cycles** (SI section S2), which produces Figures 3 and 5 and Table 1 of the paper.

It does **not** include the 1-D sediment–pore fluid reactive transport model of SI section S3, which produces Figures S1–S7. That is a separate code, described in Higgins & Schrag (2012, *EPSL* 357, 386–396, doi:10.1016/j.epsl.2012.08.030), and is published separately.

## Contents

```
matlab/original/      the MATLAB code exactly as used for the paper (unmodified)
    best_case_fig5/        preferred scenario, Fig. 5  (NeogeneSWC_BEST.m + dMdt.m)
    fig3_scenarios/        the four alternative scenarios, Fig. 3
        1_dolomite/                decline in dolomitization            (NeogeneSWC_DOL_1.m)
        2_carbonate_weathering/    more Mg-carbonate weathering         (NeogeneSWC_CARB_1.m)
        3_marine_clays/            smaller Mg sink in marine clays      (NeogeneSWC_HY_2.m)
        4_silicate_MgCa/           higher Mg/Ca of silicate weathering  (NeogeneSWC_MgCa_1.m)
matlab/corrected/     same files with the corrections below; every change is marked "% CORRECTED"
python/
    hs2015_boxmodel.py     Python port of all five runs (line-by-line translation)
    plot_fig5.py           reproduces Fig. 5 and checks it against MATLAB and the paper
    plot_fig3.py           reproduces Fig. 3 and checks it against MATLAB and the paper
    data_cenod26.csv       data plotted with the model (d26Mg, 87Sr/86Sr, fluid-inclusion Mg)
    fig5_reproduction.png, fig3_reproduction.png
validation/           reference MATLAB output (original and corrected) and curves sampled
                      from the published figures
```

## Parameters and fractionation factors

The scenario parameters, the forcings and the isotopic end-members are the
paper's own, read out of the archived drivers; `default_params()` and the
`SCENARIOS` table in `hs2015_boxmodel.py` hold them, and nothing is
re-tuned. The magnesium isotope values of the preferred case:

| | value | |
|---|---|---|
| δ²⁶Mg of carbonate weathering | −2.20‰ | −2.25 to −2.3 in the Fig. 3 scenarios |
| δ²⁶Mg of silicate weathering | −0.3‰ | |
| ε²⁶Mg, Mg-clay | −0.7‰ (α = 1.0007, Table 1) | archived best-case driver −0.5 (kept under `--published`); −0.4 in the dolomite scenario, −0.5 in the other three Fig. 3 scenarios |
| ε²⁶Mg, Mg-carbonate | +2.0‰ | +2.25 to +2.5 in the Fig. 3 scenarios |
| ε²⁶Mg, dolomite | +2.0‰ (α = 0.9980) | as the text and Table 1 state; +1.75 in the marine-clay scenario |
| ε⁴⁴Ca, carbonate | +1.1‰ | |

The archived code and the paper disagree in two places. The Fig. 3 dolomite
driver has ε = 1 for dolomite, the Fig. S11 sensitivity value, where the text
and Table 1 give α = 0.9980; correction 4 below restores the published value,
which is what matches the published curve. The best-case driver has ε = −0.5
for Mg-clays where Table 1 and the text give α = 1.0007 (ε = −0.7 by the SI's
definition ε = (1 − α) × 1000); correction 7 restores the published value,
which is what matches the drawn Fig. 5 δ26Mg once correction 1 is applied.

## Running

**MATLAB** (tested in R2026a): cd into a scenario folder and run its `NeogeneSWC_*.m` driver. Each run takes about 30 s and writes figure*.pdf. The time axis is model time in kyr: 2.0e5 = 75 Ma and 2.75e5 = present. The first 200 Myr are spin-up to steady state.

**Python** (needs numpy, scipy and matplotlib; each run takes under a second):

```
cd python
python hs2015_boxmodel.py                 # all five runs, corrected; writes one CSV per run
python hs2015_boxmodel.py --published     # all five runs, exactly as published
python hs2015_boxmodel.py best dolomite   # selected runs
python plot_fig5.py                       # Fig. 5 reproduction + comparison
python plot_fig3.py                       # Fig. 3 reproduction + comparison
```

From Python: `run_model('best')`, `run_model('dolomite', published=True)`, or override any parameter in `default_params()`, e.g. `run_model('best', ep26clay=-0.5)` for the archived clay fractionation. Scenario parameters and forcings are defined in the `SCENARIOS` table in `hs2015_boxmodel.py`.

## Corrections to the archived MATLAB (applied in matlab/corrected, and in Python by default)

Items 1 to 6 are coding errors. Item 7 is a parameter that departs from
Table 1, not a coding error.

| # | issue in the original code | affects | effect of the correction |
|---|---|---|---|
| 1 | Best case, Mg-isotope equation (`dJdt(26)`): the low-T clay sink was `J(65)*J(8)/V(3)`, the first-order form from earlier versions. In the best case `J(65)` is already a Mg flux (SI Eq. S8d), so the clay sink in the isotope budget was scaled down by [Mg]_deep | Fig. 5 δ26Mg only | δ26Mg 0.07–0.10‰ heavier throughout with the archived ε = −0.5 (see correction 7); Mg, Ca and Mg/Ca are unchanged by this item alone (verified by isolating it); conclusions unaffected |
| 2 | Best case, low-T Sr exchange (`dJdt(10)`, Sr-isotope terms): mixed the flux and water-flux forms of `J(65)`. Now written as source HySrCa·F, sink ([Sr]/[Mg])·F, which is algebraically identical to the first-order form used in the Fig. 3 runs | Sr, and through Sr the Ca and Mg/Ca of the best case | seawater 87Sr/86Sr goes from an impossible 0.60–0.67 to 0.7075; Sr 87 µM today. Sr enters the alkalinity budget (the burial stoichiometry XSr·Sr/Ca and the high-T sink term −2·Sr·W_HT), and the Mg–Ca partition is sensitive to small alkalinity imbalances: this item alone moves present-day Ca from 12.30 to 10.62 mM and Mg/Ca from 4.22 to 4.89 (up to 15.8% in Ca and 13.7% in Mg/Ca over 0–75 Ma). 4.89 is the value drawn in Fig. 5 |
| 3 | Fig. 3 runs, low-T Ca-isotope source (`dJdt(24)`) used the water flux instead of the Mg flux | nothing (all δ44Ca inputs are 0) | none |
| 4 | Dolomite scenario had `ep26dol = 1`, the Fig. S11 sensitivity value; the text and Table 1 use α = 0.9980 (ε = 2) | Fig. 3 dolomite δ26Mg | δ26Mg 0.13–0.56‰ heavier, now matching the published curve |
| 5 | Best-case diagnostics plotted the high-T Mg sink with 3e13 kg/yr, but the model used 2.75e13 | the plotted flux only | high-T flux as plotted ~9% lower |
| 6 | `ode15s` was called without its options, so the default RelTol of 1e-3 applied (the unused options line had RelTol 1e-35) | all runs, numerically | up to ~0.3% in [Mg] and ~1.7% in Mg/Ca; the corrected drivers use RelTol 1e-8, Python 1e-6 |
| 7 | Best case had `ep26clay = -0.5` where Table 1 and the text give α = 1.0007 for low-T Mg-clays (ε = −0.7). A parameter departure from the paper, not a coding error. Against the traced Fig. 5 δ26Mg curve (1–74 Ma) the archived code with its bug and −0.5 is 0.035‰ rms off; with correction 1 applied, −0.5 is 0.125‰ off and −0.7 is 0.031‰ off. Either the figure was drawn with the bug and −0.5, or without it and −0.7; Table 1 says −0.7. The dolomite scenario keeps its archived −0.4, which fits the drawn Fig. 3 curve better than −0.7 (0.076 vs 0.128‰ rms); the other three Fig. 3 drivers have −0.5 and are unchanged | Fig. 5 δ26Mg only | restores the published δ26Mg match (0.031‰ rms); Mg, Ca, Mg/Ca unchanged. `--published` keeps −0.5 |

## Validation

| comparison | max difference, 0–75 Ma |
|---|---|
| Python `published=True` vs. original MATLAB (RelTol 1e-8), all 5 runs | ≤0.005% [Mg], ≤0.034% Mg/Ca, <0.001‰ δ26Mg |
| Python corrected vs. corrected MATLAB, all 5 runs (best case run with ε clay = −0.5, see note) | ≤0.005% [Mg], ≤0.034% Mg/Ca, <0.001‰ δ26Mg |
| Present-day fluxes (best case) vs. Table 1 | 8 of 12 inside the published ranges; carbonate-weathering Ca 11.5 (range 9.0–10.8), carbonate-weathering C 13.7 (11–13), silicate-weathering Ca 2.12 (2.3–2.5) and net carbonate-burial Ca 17.4 (14.5–17.0) are outside. Inside: outgassing 4.26, silicate C 4.25, carbonate Mg 2.18, silicate Mg 2.12, high-T 1.43, low-T 0.78, dolomite 0.85, net carbonate-burial C 17.9 |
| Why those four sit outside | The table was revised after the last model run. The archived best-case driver was saved at 17:03 on 16 Dec 2014; nine minutes later, at 17:12, `Accepted version/Higgins&Schrag_EPSL_2015_Table1_REVISED.docx` (author's Dropbox, `Cenozoic seawater and climate/Higgins & Schrag (2015) - EPSL/`) set the published ranges. The draft of that morning (`Table 1.docx`, 00:42) gave carbonate-weathering C and Ca 13–15 and carbonate burial C and Ca 17.5–20, which the model's carbonate-weathering C (13.7) and burial C (17.9) fall within. The revised table's footnotes take the ranges from the literature (Gaillardet et al. 1999; "a Mg/Ca of carbonate weathering of 0.16 to 0.20"; burial "to balance"), not from model output. No later script exists, so the mismatch is the table's, not a lost run |

The reference files `validation/matlab_corrected_*.csv` were made before
correction 7 (MATLAB has not been re-run since; none is installed here), so
they hold the best case with ε clay = −0.5. The test compares the Python
corrected best case to that file with `ep26clay=-0.5`; the other four runs
are compared as they are. Re-running `matlab/corrected/best_case_fig5/NeogeneSWC_BEST.m`
will regenerate the best-case file with −0.7.

The published figure curves were redrawn by hand in Illustrator. They were sampled from the vector paths of the final figure files for comparison (`validation/fig*_traced.json`).

**Fig. 5 (preferred scenario).** δ26Mg matches within 0.07‰ (0.031‰ rms over the traced points, 1–74 Ma) with the corrected code; the archived code matches to 0.041‰ (0.035‰ rms). Mg/Ca: the corrected code gives 4.89 at present day, which is the drawn curve (the curve ends at the modern seawater value, about 5); the archived code gives 4.22. The drawn Fig. 5 Mg/Ca therefore matches the corrected code, not the archived one. Over 1–74 Ma the corrected Mg/Ca is 0.11 rms from the drawn curve, the archived 0.23. The silicate-weathering flux, the high-T and low-T clay sinks and dolomitization all match. [Mg] is about 2.5 mM below the drawn curve throughout in both versions. The carbonate-weathering panel starts at 1.4 Tmol/yr in the model against ~1.9 in the figure. A forcing matched to the drawn curve makes [Mg] ~10 mM too high, so the archived forcing is the right one.

**Fig. 3 (corrected runs vs. published curves; RMS over 74–1 Ma).**

| scenario | [Mg] (mM) | Mg/Ca | δ26Mg (‰) |
|---|---|---|---|
| 1 dolomite | 0.8 | 0.07 | 0.07 |
| 2 carbonate weathering | 2.8 (model up to 4.2 mM high, at 50 Ma) | 0.22 | 0.14 |
| 3 marine clays | 1.2 | 0.17 | 0.08 |
| 4 silicate Mg/Ca | 1.0 | 0.10 | 0.06 |

What each Fig. 3 driver does (verified against the archived files):

1. Dolomite (`NeogeneSWC_DOL_1.m`): Xdol held at 3.0 Tmol Mg/yr, then an exponential decline from 35 Ma (model t = 2.4e7) at 1.9 per 20 Myr, reaching 0.11 Tmol/yr today.
2. Carbonate weathering (`NeogeneSWC_CARB_1.m`): the Mg/Ca of carbonate weathering rises linearly from 0.01 to 0.31 over 50–0 Ma at a constant 11 Tmol/yr of Ca.
3. Marine clays (`NeogeneSWC_HY_2.m`): there is no explicit clay forcing. The clay sink is first-order in [Mg] with the model surface temperature (the only Fig. 3 driver that uses it), so it declines because T falls. Climate is driven by k_sil (falling from 75 to 53 Ma, then rising) with outgassing held constant; the other three drivers force outgassing and hold k_sil.
4. Silicate Mg/Ca (`NeogeneSWC_MgCa_1.m`): the Mg/Ca of silicate weathering starts at 0.12 and rises exponentially from 50 Ma by a factor of 17.4 (rate 2 per 35 Myr).

In the flux panels of Fig. 3, the dolomite and carbonate-weathering forcings match. The marine-clay and silicate-weathering fluxes were drawn differently from the model output (the clay flux in the figure starts at ~4.9 Tmol/yr, the model's high-T + low-T sink at ~3.3). The drawn clay-sink and silicate panels cannot be produced from the archived forcings by any single scaling (tested). Fig. 3 was revised in December 2014, and parameter changes made then were probably not saved with these files.

## Known departures from the paper

These are in the archived code and are kept as they are; the code is what made the figures. Line numbers refer to `matlab/original/` and to `python/hs2015_boxmodel.py`.

1. Mg burial in non-dolomite carbonate is in the code (`XMg = 0.03`, `NeogeneSWC_BEST.m:213`; `default_params()` line 151) with ε26 = +2, where the SI (section S2) says it is neglected. At present day it is a net sink of about 0.52 Tmol/yr, 15% of all Mg sinks. Setting it to 0 makes the run fail, so it is kept.
2. The Fig. 3 clay law is first-order, F = H2O × (T − T0)/60 × [Mg]_deep (e.g. `fig3_scenarios/1_dolomite/dMdt.m:322`; Python lines 377–378), not Eq. S8b. The effective water flux is therefore 8.5e14 × 2/60 = 2.8e13 kg/yr, not the 8.5e14 written in the driver. Three of the four Fig. 3 drivers hold T at 12 °C in this law; only `NeogeneSWC_HY_2.m` (marine clays) uses the model temperature.
3. The silicate weathering law is k_sil × exp((T − 13) × 0.08) (`dMdt.m:289`; Python line 360) where Eqs. S6 and S7 define the reference T(tp) = 12 °C. Equivalent to k_sil × 1.083 with a 12 °C reference.
4. The pressure difference between the boxes is 340 bar (`Press = [10, 350]` from zs = 100 m and zd = 3500 m, `NeogeneSWC_BEST.m:31`; Python line 264) where the SI says 370 bar.
5. Terms not in the SI equations: a first-order high-T Mg sink with α = 1 (`dMdt.m:449`, the `J(64)` term; Python line 483); a Sr cycle with its own isotope budget (`dMdt.m:421`; Python line 465); a 250 Tmol/yr organic carbon pump from the surface to the deep box (`Corg = 2500e12` per 10 yr, `dMdt.m:61`; Python line 167); a 4·Ndol alkalinity term (`dMdt.m:400`; Python line 433), with Ndol = 0 in every run.
6. The SI gives the low-T water flux as 5–7e14 kg/yr on one page and 2–7e14 on another. The best case uses 2.9e14 (Eq. S8c–d); the Fig. 3 drivers write 8.5e14 or 5.5e14 but, by item 2, apply 2.8e13 or 5.5e14 × (T − 10.5)/60.
