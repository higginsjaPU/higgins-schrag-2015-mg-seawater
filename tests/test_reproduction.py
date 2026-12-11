"""
Regression tests pinning the Python model to the MATLAB model it was
translated from, and both to the results of Higgins & Schrag (2015),
doi:10.1016/j.epsl.2015.01.003.

    pytest

The MATLAB reference output in ../validation was produced by running the
MATLAB code in this repository at RelTol 1e-8; MATLAB itself is not needed to
run these tests.
"""
import csv
import os
import sys
import warnings

import numpy as np
import pytest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, '..', 'python'))
VAL = os.path.join(HERE, '..', 'validation')
warnings.simplefilter('ignore')

from hs2015_boxmodel import run_model, SCENARIOS    # noqa: E402


def load(path):
    rows = list(csv.DictReader(open(path)))
    return {k: np.array([complex(r[k].replace('i', 'j')).real for r in rows])
            for k in rows[0]}


def regrid(ref, out, key):
    return np.interp(out['age_Ma'][::-1], ref['age_Ma'][::-1], ref[key][::-1])[::-1]


# --- the Python translation agrees with the MATLAB model -------------------
@pytest.mark.parametrize("scenario", list(SCENARIOS))
def test_python_matches_matlab_corrected(scenario):
    """The corrected MATLAB output in ../validation was made before correction 7
    (best-case ep26clay -0.5 -> -0.7), so the best case is compared with the
    archived clay fractionation. Everything else is the corrected default."""
    ref = load(os.path.join(VAL, f'matlab_corrected_{scenario}.csv'))
    out = run_model(scenario, **({'ep26clay': -0.5} if scenario == 'best' else {}))
    for key, tol in (('Mg_mM', 0.1), ('Ca_mM', 0.1), ('MgCa', 0.1)):
        rel = 100 * np.max(np.abs(out[key] - regrid(ref, out, key))
                           / np.abs(regrid(ref, out, key)))
        assert rel < tol, f"{scenario} {key}: {rel:.3f}% > {tol}%"
    d = np.max(np.abs(out['d26Mg_foram'] - regrid(ref, out, 'd26Mg_foram')))
    assert d < 0.01


@pytest.mark.parametrize("scenario", list(SCENARIOS))
def test_python_matches_matlab_as_published(scenario):
    name = 'bestcase_RelTol1e-8' if scenario == 'best' else f'fig3_{scenario}_RelTol1e-8'
    path = os.path.join(VAL, f'matlab_{name}.csv')
    ref = load(path)
    out = run_model(scenario, published=True)
    rel = 100 * np.max(np.abs(out['MgCa'] - regrid(ref, out, 'MgCa'))
                       / np.abs(regrid(ref, out, 'MgCa')))
    assert rel < 0.1


# --- the model reproduces the paper ----------------------------------------
def test_present_day_fluxes_within_table1_ranges():
    """Table 1 gives present-day fluxes in Tmol/yr for the preferred scenario.

    A 1% tolerance is allowed on the quoted bounds: silicate weathering comes
    out at 4.247 against a stated lower bound of 4.25, which is a rounding
    difference rather than a disagreement.
    """
    o = run_model('best')
    i = int(np.argmin(np.abs(o['age_Ma'])))

    def within(value, lo, hi, what):
        assert lo * 0.99 <= value <= hi * 1.01, f"{what}: {value:.3f} vs {lo}-{hi}"

    within(o['V_CO2'][i], 4.25, 5.0, 'volcanic outgassing')
    within(o['F_silW_total'][i], 4.25, 5.0, 'silicate weathering')
    within(o['F_carbW_Mg'][i], 2.0, 2.2, 'Mg from carbonate weathering')
    within(o['F_dol_Mg'][i], 0.75, 1.0, 'dolomitisation')
    within(o['F_HT'][i], 1.4, 1.6, 'high-T hydrothermal')


def test_corrected_present_day_ca_and_mgca():
    """Correction 2 (the Sr terms) moves present-day Ca from 12.30 to 10.62 mM
    and Mg/Ca from 4.22 to 4.89, which is the value drawn in Fig. 5. The
    archived code is pinned too, so a change in either shows up."""
    o = run_model('best')
    i = int(np.argmin(np.abs(o['age_Ma'])))
    assert abs(o['MgCa'][i] - 4.89) < 0.03
    assert abs(o['Ca_mM'][i] - 10.62) < 0.1
    p = run_model('best', published=True)
    assert abs(p['MgCa'][i] - 4.22) < 0.03
    assert abs(p['Ca_mM'][i] - 12.30) < 0.1


def test_clay_fractionation_default_and_published():
    """Correction 7: the corrected best case uses Table 1's epsilon (-0.7);
    published=True keeps the archived -0.5; the dolomite scenario keeps -0.4."""
    from hs2015_boxmodel import H15Model
    assert H15Model('best').p['ep26clay'] == -0.7
    assert H15Model('best', published=True).p['ep26clay'] == -0.5
    assert H15Model('dolomite').p['ep26clay'] == -0.4
    for sc in ('carbonate_weathering', 'marine_clays', 'silicate_MgCa'):
        assert H15Model(sc).p['ep26clay'] == -0.5


def test_seawater_mgca_rises_over_the_cenozoic():
    """The central observation the paper sets out to explain."""
    o = run_model('best')
    young = o['MgCa'][np.argmin(np.abs(o['age_Ma']))]
    old = o['MgCa'][np.argmin(np.abs(o['age_Ma'] - 40))]
    assert young / old > 2.0
    assert 40 < o['Mg_mM'][np.argmin(np.abs(o['age_Ma']))] < 60


@pytest.mark.parametrize("scenario,sign", [
    ('dolomite', -1), ('carbonate_weathering', -1),   # carbonate driven: d26Mg falls
    ('marine_clays', +1), ('silicate_MgCa', +1),      # silicate driven: d26Mg rises
])
def test_fig3_carbonate_and_silicate_scenarios_differ_in_sign(scenario, sign):
    """The paper's central argument: the two families of scenarios move the
    d26Mg of seawater in opposite directions over the Neogene."""
    o = run_model(scenario)
    at = lambda a: float(np.interp(a, o['age_Ma'][::-1], o['d26Mg_foram'][::-1]))
    change = at(0) - at(40)
    assert np.sign(change) == sign
    if sign < 0:
        assert change < -0.5          # a drop of about 1 per mil
    else:
        assert abs(change) < 0.5      # only a small change


def test_preferred_scenario_keeps_d26Mg_nearly_constant():
    """Fig. 5: Mg/Ca rises while d26Mg stays within the data scatter."""
    o = run_model('best')
    at = lambda a: float(np.interp(a, o['age_Ma'][::-1], o['d26Mg_foram'][::-1]))
    assert abs(at(0) - at(40)) < 0.3


def test_seawater_sr_is_physically_plausible():
    """The corrected Sr bookkeeping must stay near the rock end-members."""
    o = run_model('best')
    assert np.all(o['Sr87_86_sw'] > 0.7050)
    assert np.all(o['Sr87_86_sw'] < 0.7100)
