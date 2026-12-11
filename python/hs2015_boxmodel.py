"""
Two-box model of the Cenozoic C, alkalinity, Ca, Mg (and Sr) cycles.

Python translation of the MATLAB code behind

    Higgins, J.A. and Schrag, D.P. (2015) The Mg isotopic composition of
    Cenozoic seawater - evidence for a link between Mg-clays, seawater Mg/Ca,
    and climate. Earth Planet. Sci. Lett. 416, 73-81.
    doi:10.1016/j.epsl.2015.01.003   (model described in SI S2)

Scenarios (see SCENARIOS below):
    'best'                   Fig. 5, preferred scenario: T-dependent Mg sink in
                             low-T marine clays (NeogeneSWC_BEST.m + dMdt.m)
    'dolomite'               Fig. 3, decline in dolomitization (NeogeneSWC_DOL_1.m)
    'carbonate_weathering'   Fig. 3, rise in Mg/Ca of carbonate weathering (NeogeneSWC_CARB_1.m)
    'marine_clays'           Fig. 3, decline in the marine clay sink (NeogeneSWC_HY_2.m)
    'silicate_MgCa'          Fig. 3, rise in Mg/Ca of silicate weathering (NeogeneSWC_MgCa_1.m)

The translation is literal. The state vector keeps the original 84-element
layout, and comments give the MATLAB (1-based) index of each element. Model
time is in 10-yr steps (t = 2.75e7 is 275 Myr). The first 200 Myr are spin-up;
age = 75 Ma at t = 2.0e7. Fluxes inside the model are mol per 10 yr.

published=False (default) applies the corrections listed in FIXES.
published=True reproduces the code exactly as used for the paper's figures.

Usage
-----
    python hs2015_boxmodel.py                  # all scenarios, corrected
    python hs2015_boxmodel.py --published      # all scenarios, as published
    from hs2015_boxmodel import run_model; out = run_model('best')
"""

import argparse

import numpy as np
from scipy.integrate import solve_ivp

FIXES = """
Corrections applied when published=False:

1. Low-T clay term in the deep-box Mg-isotope equation (best case only).
   dMdt.m wrote the clay sink as J(65)*J(8)/V(3), the first-order form from the
   older model, but in the best case J(65) is already a Mg flux (SI Eq. S8d).
   The isotope budget now uses the same Mg flux as the Mg budget. Effect:
   d26Mg of the best case ~0.07-0.10 per mil heavier; Mg, Ca, Mg/Ca unchanged.
2. Low-T Sr exchange (best case only). The Sr source and sink, and the Sr
   isotope source, mixed the flux and water-flux forms of J(65). They are now
   written in terms of the Mg flux F: source HySrCa*F, sink ([Sr]/[Mg])*F. This
   is algebraically identical to the first-order form used in the Fig. 3
   scenarios, so those are unaffected. Effect: Sr and 87Sr/86Sr of the best
   case only (not discussed in the paper).
3. Low-T Ca-isotope source (Fig. 3 scenarios). It was d44hydro*J(65) with J(65)
   a water flux; now d44hydro times the Mg flux. All d44Ca inputs are 0, so the
   numerical effect is nil.
4. Dolomite scenario: ep26dol = 2 (alpha = 0.9980, as stated in the text and
   Table 1) instead of 1 (the Fig. S11 sensitivity value left in
   NeogeneSWC_DOL_1.m). Reproduces the published Fig. 3 d26Mg curve.
5. Diagnostics: the reported high-T hydrothermal Mg flux is the one the model
   actually uses (the MATLAB best-case plot used 3e13 instead of 2.75e13 kg/yr).
6. Solver: ode15s was called without options (RelTol 1e-3). This code
   integrates to rtol 1e-6 regardless of the published flag.
7. Best case: ep26clay = -0.7 (alpha = 1.0007 for low-T Mg-clays, as given in
   Table 1 and the text) instead of the archived -0.5. This is a parameter
   departure from the paper, not a coding error. With correction 1 applied,
   -0.5 puts the best-case d26Mg 0.125 per mil (rms) off the drawn Fig. 5
   curve; -0.7 puts it 0.031 off, the same distance as the archived code with
   its bug. The dolomite scenario keeps its archived -0.4, which matches the
   drawn Fig. 3 curve better than -0.7 (rms 0.076 against 0.128).
   published=True keeps -0.5.
"""


# ----------------------------------------------------------------------------
# Carbonate-system constants (KcarbMg.m)
# ----------------------------------------------------------------------------
R_GAS = 83.131


def _k1(T, S, P):
    tmp = 0.0846834 * S - 0.00654208 * S ** 1.5 + np.log(1 - 0.001005 * S)
    k = np.exp(2.83655 - 2307.1266 / (T + 273.15) - 1.5529413 * np.log(T + 273.15)
               - (0.207608410 + 4.0484 / (T + 273.15)) * S ** 0.5 + tmp)
    dv = -25.50 + 0.1271 * T
    kap = -0.00308 + T * 0.0877e-3
    return k * np.exp(-dv * P / (R_GAS * (T + 273.15)) + 0.5 * (kap * P ** 2 / (R_GAS * (T + 273.15))))


def _k2(T, S, P):
    tmp = 0.1130822 * S - 0.00846934 * S ** 1.5 + np.log(1 - 0.001005 * S)
    k = np.exp(-9.226508 - 3351.6106 / (T + 273.15) - 0.2005743 * np.log(T + 273.15)
               - (0.106901773 + 23.9722 / (T + 273.15)) * S ** 0.5 + tmp)
    dv = -15.82 - 0.0219 * T
    kap = 0.00113 - T * 0.1475e-3
    return k * np.exp(-dv * P / (R_GAS * (T + 273.15)) + 0.5 * (kap * P ** 2 / (R_GAS * (T + 273.15))))


def _kh(T, S):
    TK = T + 273.15
    return np.exp(9345.17 / TK - 60.2409 + 23.3585 * np.log(TK / 100)
                  + S * (0.023517 - 0.00023656 * TK + 0.0047036 * (TK / 100) ** 2))


def _kspc(T, S, P):
    TK = T + 273.15
    tmp = (-0.77712 + 0.0028426 * TK + 178.34 / TK) * S ** 0.5 - 0.07711 * S + 0.0041249 * S ** 1.5
    k = 10 ** (-171.9065 - 0.077993 * TK + 2839.319 / TK + 71.595 * np.log10(TK) + tmp)
    dv = -48.76 + 0.5304 * T
    kap = -0.01176 + T * 0.3692e-3
    return k * np.exp(-dv * P / (R_GAS * TK) + 0.5 * (kap * P ** 2 / (R_GAS * TK)))


def _k1s(T, S):
    TK = T + 273.15
    return 10 ** -(-98.080 + 5765.4 / TK + 15.0455 * np.log(TK) - 0.157 * S ** 0.5 + 0.0135 * S)


def _kw(T, S):
    TK = T + 273.15
    return np.exp(148.96502 - 13847.26 / TK - 23.6521 * np.log(TK)
                  + (118.67 / TK - 5.977 + 1.0495 * np.log(TK)) * S ** 0.5 - 0.01615 * S)


def kcarb(T, S, P):
    """Return [Kh, K1, K2, K1s, KspC, Kw] (same order as KcarbMg.m output)."""
    return [_kh(T, S), _k1(T, S, P), _k2(T, S, P), _k1s(T, S), _kspc(T, S, P), _kw(T, S)]


# ----------------------------------------------------------------------------
# Parameters
# ----------------------------------------------------------------------------
def default_params():
    """Parameters common to all runs; values are those of the best case.

    Fluxes named *_10yr are in mol per 10-yr model step, as in the MATLAB code.
    """
    return dict(
        # geometry
        Aoc=361e12, Doc=3800.0, Vatm=1.773e20, zs=100.0, zd=3500.0,
        Ts_i=20.0, Tgrad_i=13.0, Sal=(35.0, 35.0),
        # initial conditions (mol/L)
        ALK_init=2.0e-3, TCO2_init=2.4e-3, Ca_init=28.3e-3, Mg_init=35.1e-3, Sr_init=500e-6,
        d26Mg_init=-0.6, d8786Sr_init=0.708,
        # mixing: fraction of surface-box volume exchanged per 10 yr
        mix_frac=0.4,
        # carbonate weathering (Ca, mol/10 yr) and its Mg/Ca, Sr/Ca
        WcCA_10yr=7.5e12 * 10, WcMGCA=0.19, WcSRCA=0.12 * 10e-3,
        # silicate weathering: Mg/Ca, Sr/Ca, and weatherability ksil (mol/10 yr)
        WsMGCA=1.0, WsSRCA=2.2e-3, Ksil_10yr=48e12,
        # carbonate precipitation/dissolution
        kp=11e12, kps=1e10, kd_factor=400.0, DOm=0.89, XMg=0.03, XSr=0.15, fDISS_so=0.25,
        # dolomite: Ndol (Mg, Ca, DIC from SW) and Xdol (Mg-for-Ca exchange), mol Mg/10 yr
        Ndol_10yr=0.0, Xdol_10yr=0.85e12 * 10,
        # hydrothermal
        HySrCa=0.0011,
        H2O_highT=2.75e13,      # kg/yr, high-T (axial) water flux; quantitative Mg removal
        # low-T clay Mg sink. 'fisher_wheat': flux law of SI Eq. S8c-d (best case);
        # 'first_order': F = H2O_lowT * (T_lowT - lowT_T0)/60 * [Mg]_deep (Fig. 3 runs),
        # with T_lowT = model surface T if lowT_T_dependent else lowT_T_fixed.
        clay_law='fisher_wheat',
        H2O_lowT=29.05e13,      # kg/yr
        T_offset_lowT=9.0,      # deg C, ridge-flank T minus mean surface T (fisher_wheat)
        lowT_T_dependent=True, lowT_T_fixed=12.0, lowT_T0=10.0,
        # volcanic CO2 (mol C per 10-yr step, as used in dMdt.m)
        Vmorb=2.5e13, Varc=4e13,
        # biological pump, mol C/10 yr from surface to deep box
        Corg=2500e12,
        # isotopes (per mil); eps = fractionation (sink delta = SW delta - eps)
        # ep26clay: -0.7 is Table 1 (alpha 1.0007); the archived driver has -0.5 (FIXES item 7)
        d26carbW=-2.20, d26silW=-0.3, ep26clay=-0.7, ep26carb=2.0, ep26dol=2.0,
        d44carbW=0.0, d44silW=0.0, d44hydro=0.0, d44dol=0.0, ep44carb=1.1, ep44dol=0.0,
        d8786carbW=0.70755, d8786silW=0.710, d8786hydro=0.7027,
        # climate: T = C1*ln(pCO2/280 ppm) + 12 (SI Eq. S6); weathering e-folding (S7)
        C1=5.0, T_pi=12.0, pCO2_pi=280e-6, sil_T_ref=13.0, sil_k=0.08,
        Tgrad=10.0,              # surface-deep T difference used inside dMdt.m
        t_end=2.75e7, t_out_step=1e5,
    )


# ----------------------------------------------------------------------------
# Forcings: piecewise rates dJ/dt (per 10-yr step) for one state variable.
# Each entry: (MATLAB state index, [(t_start, t_stop, rate(t, Jk)), ...]).
# Outside the listed intervals dJ/dt = 0.
# ----------------------------------------------------------------------------
OUTGASSING = (52, [(2e7, 2.22e7, lambda t, x: 1.25 * x / 60e5),
                   (2.22e7, 2.75e7, lambda t, x: -x * 2.05 / 40e5)])

SCENARIOS = {
    'best': dict(
        description='Fig. 5: T-dependent Mg sink in low-T marine clays (preferred)',
        matlab='best_case_fig5/NeogeneSWC_BEST.m + dMdt.m',
        params={},
        published_params=dict(ep26clay=-0.5),   # archived value; corrected default is Table 1's -0.7
        forcings=[OUTGASSING,
                  (54, [(2e7, 2.12e7, lambda t, x: -3.5e13 / 0.12e7),
                        (2.12e7, 2.37e7, lambda t, x: +7.5e13 / 0.25e7)])],
    ),
    'dolomite': dict(
        description='Fig. 3: decline in dolomitization',
        matlab='fig3_scenarios/1_dolomite/NeogeneSWC_DOL_1.m + dMdt.m',
        params=dict(WcCA_10yr=12e12 * 10, WcMGCA=0.2, WsMGCA=0.9, Xdol_10yr=3.0e12 * 10,
                    d26carbW=-2.25, ep26clay=-0.4, ep26carb=2.25, ep26dol=2.0,
                    H2O_highT=3e13, clay_law='first_order', H2O_lowT=8.5e14,
                    lowT_T_dependent=False, lowT_T_fixed=12.0, lowT_T0=10.0),
        published_params=dict(ep26dol=1.0),
        forcings=[OUTGASSING,
                  (38, [(2.4e7, 2.75e7, lambda t, x: -x * 1.9 / 20e5)])],
    ),
    'carbonate_weathering': dict(
        description='Fig. 3: increase in Mg/Ca of carbonate weathering',
        matlab='fig3_scenarios/2_carbonate_weathering/NeogeneSWC_CARB_1.m + dMdt.m',
        params=dict(WcCA_10yr=11e12 * 10, WcMGCA=0.01, Xdol_10yr=1e12 * 10,
                    d26carbW=-2.3, ep26clay=-0.5, ep26carb=2.5,
                    H2O_highT=3e13, clay_law='first_order', H2O_lowT=8.5e14,
                    lowT_T_dependent=False, lowT_T_fixed=12.0, lowT_T0=10.0),
        forcings=[OUTGASSING,
                  (80, [(2.25e7, 2.75e7, lambda t, x: 0.30 / 50e5)])],
    ),
    'marine_clays': dict(
        description='Fig. 3: decline in the Mg sink in marine clays',
        matlab='fig3_scenarios/3_marine_clays/NeogeneSWC_HY_2.m + dMdt_HY2.m',
        params=dict(WcCA_10yr=12e12 * 10, WcMGCA=0.165, Xdol_10yr=0.6e12 * 10,
                    Vmorb=2e13, Varc=3e13, d26carbW=-2.25, ep26clay=-0.5, ep26carb=2.5, ep26dol=1.75,
                    Ksil_10yr=34e12,
                    H2O_highT=3e13, clay_law='first_order', H2O_lowT=5.5e14,
                    lowT_T_dependent=True, lowT_T0=10.5),
        forcings=[(39, [(2e7, 2.22e7, lambda t, x: -x / 180e5),
                        (2.22e7, 2.75e7, lambda t, x: +x * 0.5 / 42e5)])],
    ),
    'silicate_MgCa': dict(
        description='Fig. 3: increase in Mg/Ca of silicate weathering',
        matlab='fig3_scenarios/4_silicate_MgCa/NeogeneSWC_MgCa_1.m + dMdt_MgCa_1.m',
        params=dict(WcCA_10yr=12e12 * 10, WsMGCA=0.12, d26carbW=-2.25, ep26clay=-0.5, ep26carb=2.5,
                    H2O_highT=3e13, clay_law='first_order', H2O_lowT=8.5e14,
                    lowT_T_dependent=False, lowT_T_fixed=12.0, lowT_T0=10.5),
        forcings=[OUTGASSING,
                  (82, [(2.25e7, 2.75e7, lambda t, x: 2 * x / 35e5)])],
    ),
}


# ----------------------------------------------------------------------------
# Model
# ----------------------------------------------------------------------------
class H15Model:
    def __init__(self, scenario='best', published=False, **overrides):
        if scenario not in SCENARIOS:
            raise KeyError(f"unknown scenario {scenario!r}; choose from {list(SCENARIOS)}")
        sc = SCENARIOS[scenario]
        p = default_params()
        p.update(sc['params'])
        if published:
            p.update(sc.get('published_params', {}))
        unknown = set(overrides) - set(p)
        if unknown:
            raise KeyError(f"unknown parameter(s): {sorted(unknown)}")
        p.update(overrides)
        self.p, self.scenario, self.published = p, scenario, published
        self.forcings = [(k - 1, pieces) for k, pieces in sc['forcings']]
        Aoc = p['Aoc']
        self.Voc = Aoc * p['Doc'] * 100 ** 3 / 1000       # L
        Vs = Aoc * p['zs'] * 100 ** 3 / 1000
        self.V = np.array([p['Vatm'], Vs, self.Voc - Vs])  # [atm (mol), surface (L), deep (L)]
        self.Press = (p['zs'] / 10, p['zd'] / 10)
        self.Sal = p['Sal']
        self.Trans = p['mix_frac'] * Vs
        self.Sr8886 = 0.8258 / 0.0986
        self.J0 = self._initial_state()

    def breakpoints(self):
        b = {0.0, 1e3, 1e5, self.p['t_end']}
        for _, pieces in self.forcings:
            for a, c, _ in pieces:
                b.update([a, c])
        return sorted(x for x in b if x <= self.p['t_end'])

    # -- initial state (driver scripts) ------------------------------------------
    def _initial_state(self):
        p, V, Voc = self.p, self.V, self.Voc
        Temp_i = (p['Ts_i'], p['Ts_i'] - p['Tgrad_i'])
        Ks = kcarb(Temp_i[0], self.Sal[0], self.Press[0])
        Kd = kcarb(Temp_i[1], self.Sal[1], self.Press[1])
        J = np.zeros(84)
        fs, fd = V[1] / Voc, V[2] / Voc

        def pair(i, total):         # i is the MATLAB index of the surface box
            J[i - 1], J[i] = total * fs, total * fd

        pair(1, p['ALK_init'] * Voc)
        pair(3, p['TCO2_init'] * Voc)
        J[2] += 1e-6 * p['Vatm']    # atmospheric CO2 lumped with surface box
        pair(5, p['Ca_init'] * Voc)
        pair(7, p['Mg_init'] * Voc)
        pair(9, p['Sr_init'] * Voc)
        # 11-20: PO4, Corg, O2, SO4, H2S (inactive, zero)
        # 21-30: isotope "mass x delta" tracers
        pair(25, p['Mg_init'] * Voc * p['d26Mg_init'])
        dsr = p['d8786Sr_init']
        pair(27, p['Sr_init'] * Voc * (1 / (1 + 1 / (dsr * (1 / self.Sr8886)) + 1 / dsr)))
        # 31-36 Carb = [kp kps kd DOm XMg XSr]
        J[30:36] = [p['kp'], p['kps'], p['kd_factor'] * p['kp'], p['DOm'], p['XMg'], p['XSr']]
        # 37-38 Dol, 39 Ksil
        J[36:38] = [p['Ndol_10yr'], p['Xdol_10yr']]
        J[38] = p['Ksil_10yr']
        # 40-45 surface K's, 46-51 deep K's
        J[39:45] = Ks
        J[45:51] = Kd
        # 52-53 outgassing
        J[51:53] = [p['Vmorb'], p['Varc']]
        # 54-61 Weath = [WcCA WsCA WcMG WsMG WcSR WsSR WcALK WsALK]
        WcCA = p['WcCA_10yr']
        WsCA = 2e12 * 10
        WcMG, WcSR = p['WcMGCA'] * WcCA, p['WcSRCA'] * WcCA
        WsMG, WsSR = p['WsMGCA'] * WsCA, p['WsSRCA'] * WsCA
        J[53:61] = [WcCA, WsCA, WcMG, WsMG, WcSR, WsSR,
                    2 * (WcCA + WcMG + WcSR), 2 * WsCA + 2 * WsMG + 2 * WsSR]
        # 62-65 Hydro = [HyLowCA HyHighCA HyHighMG HyLowMG]
        J[61:65] = [1.0, 1.0, 3e13 * 10, 1e16 * 10]
        # 66-79 Isotope
        J[65:79] = [p['d26carbW'], p['d26silW'], p['ep26clay'], p['ep26carb'], p['ep26dol'],
                    p['d44carbW'], p['d44silW'], p['d44hydro'], p['d44dol'], p['ep44carb'],
                    p['ep44dol'], p['d8786carbW'], p['d8786silW'], p['d8786hydro']]
        # 80-83 WeathRatios = [WcMGCA WcSRCA WsMGCA WsSRCA]
        J[79:83] = [p['WcMGCA'], p['WcSRCA'], p['WsMGCA'], p['WsSRCA']]
        J[83] = 20.0                # tempT placeholder (not used dynamically)
        return J

    # -- carbonate speciation ----------------------------------------------------
    def _speciation(self, J):
        V = self.V
        Kh, K1, K2 = J[39], J[40], J[41]
        A = J[0] + J[0] * (V[0] / (Kh * V[1]))
        B = J[0] * K1 - J[2] * K1
        C = J[0] * K1 * K2 - 2 * J[2] * K1 * K2
        Hs = (-B + np.sqrt(B ** 2 - 4 * A * C)) / (2 * A)
        CO3s = (K1 * K2 / Hs ** 2) * J[2] / (V[0] / Kh + V[1] + V[1] * K1 / Hs + V[1] * K1 * K2 / Hs ** 2)
        pCO2s = CO3s * Hs ** 2 / (Kh * K1 * K2)
        HCO3s = CO3s * Hs / K2
        CO2s = HCO3s * Hs / K1
        TCO2s = CO3s + HCO3s + CO2s

        K1d, K2d = J[46], J[47]
        A1 = J[1]
        B1 = J[1] * K1d - J[3] * K1d
        C1 = J[1] * K1d * K2d - 2 * J[3] * K1d * K2d
        Hd = (-B1 + np.sqrt(B1 ** 2 - 4 * A1 * C1)) / (2 * A1)
        CO2d = (J[1] / V[2]) / (K1d / Hd + 2 * K1d * K2d / Hd ** 2)
        HCO3d = CO2d * K1d / Hd
        CO3d = HCO3d * K2d / Hd
        return dict(Hs=Hs, CO3s=CO3s, pCO2s=pCO2s, TCO2s=TCO2s, Hd=Hd, CO3d=CO3d,
                    TCO2d=CO3d + HCO3d + CO2d)

    def temperature(self, pCO2):
        p = self.p
        return p['C1'] * np.log(pCO2 / p['pCO2_pi']) + p['T_pi']

    def weathering(self, J, T):
        """Silicate weathering (mol/10 yr), SI Eq. S7: returns (Ca, Mg, Sr)."""
        p = self.p
        wsil = J[38] * np.exp((T - p['sil_T_ref']) * p['sil_k'])
        norm = 1 / (1 + J[81] + J[82])
        return norm * wsil, J[81] * norm * wsil, J[82] * norm * wsil

    def hydrothermal(self, J, T):
        """Mg fluxes (mol/10 yr): high-T and low-T clay sinks, plus the low-T
        water flux W (kg/10 yr) where the first-order law applies."""
        p = self.p
        Mg_d = J[7] / self.V[2]
        F_HT = 10 * p['H2O_highT'] * Mg_d
        if p['clay_law'] == 'fisher_wheat':
            # SI Eq. S8c-d: Mg removed = H2O x (53 - Mg_out) mmol/kg
            Mg_out = 73.45 - 1.13 * (T + p['T_offset_lowT'])
            F_LT = 10 * p['H2O_lowT'] * (53 - Mg_out) / 1000
            W_LT = None
        elif p['clay_law'] == 'first_order':
            T_lt = T if p['lowT_T_dependent'] else p['lowT_T_fixed']
            W_LT = 10 * p['H2O_lowT'] * ((T_lt - p['lowT_T0']) / 60)
            F_LT = W_LT * Mg_d
        else:
            raise ValueError(f"unknown clay_law {p['clay_law']!r}")
        return F_HT, F_LT, W_LT

    # -- right-hand side (dMdt.m) --------------------------------------------
    def rhs(self, t, J):
        p, V, Trans, Sal, Press = self.p, self.V, self.Trans, self.Sal, self.Press
        pub = self.published
        d = np.zeros(84)
        sp = self._speciation(J)
        CO3s, CO3d, pCO2s, TCO2s = sp['CO3s'], sp['CO3d'], sp['pCO2s'], sp['TCO2s']

        Precip = 10 * 0.5 * J[30] * ((J[4] / V[1]) * CO3s / J[43] - 1) ** 2
        Diss = 0.0 if t < 1e5 else 10 * 0.5 * J[32] * (1 - ((J[5] / V[2]) * CO3d / J[49])) ** 2

        T = self.temperature(pCO2s)
        Td = T - p['Tgrad']
        Corg = p['Corg']

        # equilibrium constants relax to their T-dependent values (10-yr timescale)
        if t >= 1e3:
            d[39] = _kh(T, Sal[0]) - J[39]
            d[40] = _k1(T, Sal[0], Press[0]) - J[40]
            d[41] = _k2(T, Sal[0], Press[0]) - J[41]
            d[43] = _kspc(T, Sal[0], Press[0]) - J[43]
            d[46] = _k1(Td, Sal[1], Press[1]) - J[46]
            d[47] = _k2(Td, Sal[1], Press[1]) - J[47]
            d[49] = _kspc(Td, Sal[1], Press[1]) - J[49]

        # scenario forcings
        for k, pieces in self.forcings:
            for a, b, rate in pieces:
                if a <= t < b:
                    d[k] = rate(t, J[k])
                    break

        # weathering fluxes (dMdt.m J(55)-J(61))
        CaSil, MgSil, SrSil = self.weathering(J, T)
        MgCarbW, SrCarbW = J[53] * J[79], J[53] * J[80]
        ALKcarbW = 2 * (J[53] + MgCarbW + SrCarbW)
        ALKsilW = 2 * (CaSil + MgSil + SrSil)

        # hydrothermal: J(62) = J(63) = 1 (Ca released per Mg removed)
        F_HT, F_LT, W_LT = self.hydrothermal(J, T)
        W_HT = 10 * p['H2O_highT']
        first_order = W_LT is not None

        SrCaSW = J[8] / J[4]
        cb = 1 + J[34] + J[35] * J[8] / J[4]
        fD = p['fDISS_so']
        HySrCa = p['HySrCa']

        # alkalinity
        d[0] = (ALKcarbW + ALKsilW - 2 * Precip * cb + Trans * J[1] / V[2] - Trans * J[0] / V[1]
                + fD * 2 * Diss * cb - 4 * J[36])
        d[1] = (Trans * J[0] / V[1] - Trans * J[1] / V[2] + (1 - fD) * 2 * Diss * cb
                + 2 * HySrCa * F_HT - 2 * (J[9] * W_HT / V[2]))
        # DIC
        d[2] = (J[51] + J[52] + J[53] + MgCarbW + SrCarbW - Precip * cb + fD * Diss * cb
                + Trans * J[3] / V[2] - Trans * TCO2s - 2 * J[36] - Corg)
        d[3] = -Trans * J[3] / V[2] + Trans * TCO2s + (1 - fD) * Diss * cb + Corg
        # Ca
        d[4] = (J[53] + CaSil + Trans * J[5] / V[2] - Trans * J[4] / V[1] - Precip - J[36]
                + J[37] + fD * Diss)
        d[5] = F_HT + F_LT - Trans * J[5] / V[2] + Trans * J[4] / V[1] + (1 - fD) * Diss
        # Mg
        d[6] = (MgCarbW + MgSil + Trans * J[7] / V[2] - Trans * J[6] / V[1] - Precip * J[34]
                + Diss * fD * J[34] - J[36] - J[37])
        d[7] = -F_HT - F_LT - Trans * J[7] / V[2] + Trans * J[6] / V[1] + Diss * (1 - fD) * J[34]

        # Sr: low-T exchange. As published, the best case used J(65) (a Mg flux)
        # where the first-order code had a water flux (FIXES item 2).
        if first_order:
            SrLT_sink = J[9] * W_LT / V[2]          # = ([Sr]/[Mg]) * F_LT
            SrLT_iso_src = HySrCa * F_LT
            SrLT_iso_sink = J[27] * W_LT / V[2]
        elif pub:
            SrLT_sink = J[9] * F_LT / V[2]
            SrLT_iso_src = HySrCa * F_LT * J[7] / V[2]
            SrLT_iso_sink = J[27] * F_LT / V[2]
        else:
            SrLT_sink = (J[9] / J[7]) * F_LT
            SrLT_iso_src = HySrCa * F_LT
            SrLT_iso_sink = (J[27] / J[7]) * F_LT
        d[8] = (SrCarbW + SrSil + Trans * J[9] / V[2] - Trans * J[8] / V[1]
                - Precip * J[35] * (J[8] / J[4]) + Diss * fD * J[35] * (J[8] / J[4]))
        d[9] = (HySrCa * F_HT + HySrCa * F_LT - Trans * J[9] / V[2] + Trans * J[8] / V[1]
                + Diss * (1 - fD) * J[35] * (J[8] / J[4]) - J[9] * W_HT / V[2] - SrLT_sink)

        # Ca isotopes (all d44Ca inputs are zero; kept for completeness, FIXES item 3)
        CaLT_iso = J[72] * (W_LT if (first_order and pub) else F_LT)
        d[22] = (J[70] * J[53] + J[71] * CaSil + Trans * J[23] / V[2] - Trans * J[22] / V[1]
                 - Precip * (1 - J[34] - J[35] * SrCaSW) * (J[22] / J[4] - J[74])
                 + Diss * fD * (1 - J[34] - J[35] * SrCaSW) * (J[22] / J[4] - J[74])
                 - J[36] * (J[22] / J[4] - J[75]) + J[37] * J[73])
        d[23] = (J[72] * F_HT + CaLT_iso - Trans * J[23] / V[2]
                 + Trans * J[22] / V[1] + Diss * (1 - fD) * (1 - J[34] - J[35] * SrCaSW) * (J[22] / J[4] - J[74]))

        # Mg isotopes. As published, the best case scaled the clay sink by [Mg]_deep (FIXES item 1).
        clay_iso = F_LT * J[7] / V[2] if (pub and not first_order) else F_LT
        d[24] = (Trans * J[25] / V[2] - Trans * J[24] / V[1] + J[65] * MgCarbW + J[66] * MgSil
                 - Precip * J[34] * (J[24] / J[6] - J[68]) + Diss * fD * J[34] * (J[24] / J[6] - J[68])
                 - J[36] * (J[24] / J[6] - J[69]) - J[37] * (J[24] / J[6] - J[69]))
        d[25] = (Trans * J[24] / V[1] - Trans * J[25] / V[2] - (J[25] / J[7] - J[67]) * clay_iso
                 - (J[25] / J[7]) * F_HT + Diss * (1 - fD) * J[34] * (J[24] / J[6] - J[68]))

        # Sr isotopes
        S = self.Sr8886
        r = lambda x: 1 / (1 + 1 / ((1 / S) * x) + 1 / x)
        d[26] = (Trans * J[27] / V[2] - Trans * J[26] / V[1] - Precip * J[35] * SrCaSW * (J[26] / J[8])
                 + SrCarbW * r(J[76]) + SrSil * r(J[77]) + Diss * fD * J[35] * SrCaSW * (J[26] / J[8]))
        HySrSO = HySrCa * r(J[78]) * F_HT + r(J[78]) * SrLT_iso_src
        HySrSI = J[27] * W_HT / V[2] + SrLT_iso_sink
        d[27] = (-Trans * J[27] / V[2] + Trans * J[26] / V[1] + HySrSO - HySrSI
                 + Diss * (1 - fD) * J[35] * SrCaSW * J[26] / J[8])
        return d

    # -- diagnostics (post-processing section of the driver scripts) ----------
    def diagnostics(self, t, J):
        V = self.V
        sp = self._speciation(J)
        T = self.temperature(sp['pCO2s'])
        CaSil, MgSil, SrSil = self.weathering(J, T)
        F_HT, F_LT, _ = self.hydrothermal(J, T)
        per_yr = 1 / 10 / 1e12   # mol/10 yr -> Tmol/yr
        Rsr = J[26] / J[8]
        return dict(
            model_time_Myr=t * 10 / 1e6,
            age_Ma=75 - (t * 10 / 1e6 - 200),
            T_C=T, pCO2_ppm=sp['pCO2s'] * 1e6,
            pH_surface=-np.log10(sp['Hs']),
            Mg_mM=J[6] / V[1] * 1e3, Ca_mM=J[4] / V[1] * 1e3, Sr_uM=J[8] / V[1] * 1e6,
            MgCa=J[6] / J[4],
            d26Mg_sw=J[24] / J[6],
            d26Mg_foram=J[24] / J[6] - 3.85,
            Sr87_86_sw=Rsr * (1 + self.Sr8886) / (1 - Rsr),
            F_carbW_Mg=J[53] * J[79] * per_yr,
            F_silW_Mg=MgSil * per_yr,
            F_silW_total=(CaSil + MgSil + SrSil) * per_yr,
            F_carbW_Ca=J[53] * per_yr,
            F_dol_Mg=(J[36] + J[37]) * per_yr,
            F_HT=F_HT * per_yr,
            F_LT=F_LT * per_yr,
            V_CO2=(J[51] + J[52]) / 10 / 1e12,
            ksil=J[38],
        )


def run_model(scenario='best', published=False, rtol=1e-6, atol=None, method='BDF',
              verbose=False, **overrides):
    """Integrate one scenario; return a dict of numpy arrays for the last 75 Myr."""
    m = H15Model(scenario, published=published, **overrides)
    p = m.p
    t_eval = np.arange(0, p['t_end'] + 1, p['t_out_step'])
    if atol is None:
        atol = np.maximum(np.abs(m.J0) * 1e-12, 1e-30)
    # stop the integrator wherever a forcing switches on or off
    breaks = m.breakpoints()
    ts, Js = [], []
    J = m.J0.copy()
    for a, b in zip(breaks[:-1], breaks[1:]):
        te = np.union1d(t_eval[(t_eval >= a) & (t_eval <= b)], [b])
        # trial steps of the implicit solver can briefly give pCO2 <= 0 (log -> nan);
        # the step is then rejected, so these warnings are harmless
        with np.errstate(invalid='ignore', divide='ignore'):
            sol = solve_ivp(m.rhs, (a, b), J, method=method, t_eval=te, rtol=rtol, atol=atol)
        if not sol.success:
            raise RuntimeError(f"integration failed on [{a:g}, {b:g}]: {sol.message}")
        J = sol.y[:, -1]
        is_out = np.isin(sol.t, t_eval)
        ts.append(sol.t[is_out])
        Js.append(sol.y[:, is_out])
        if verbose:
            print(f"  integrated {a:9.3g} -> {b:9.3g}  ({sol.nfev} RHS evaluations)")
    t, idx = np.unique(np.concatenate(ts), return_index=True)
    Y = np.concatenate(Js, axis=1)[:, idx]
    keep = t >= 2e7 - 1
    diag = [m.diagnostics(tt, Y[:, i]) for tt, i in zip(t[keep], np.where(keep)[0])]
    out = {k: np.array([dd[k] for dd in diag]) for k in diag[0]}
    out['_model'] = m
    return out


def write_csv(out, path):
    keys = [k for k in out if not k.startswith('_')]
    with open(path, 'w') as f:
        f.write(','.join(keys) + '\n')
        for i in range(len(out['age_Ma'])):
            f.write(','.join(f"{out[k][i]:.6g}" for k in keys) + '\n')


if __name__ == '__main__':
    import time
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('scenarios', nargs='*', default=list(SCENARIOS),
                    help=f"any of {list(SCENARIOS)} (default: all)")
    ap.add_argument('--published', action='store_true',
                    help='reproduce the code exactly as used for the paper (no corrections)')
    args = ap.parse_args()
    tag = 'published' if args.published else 'corrected'
    for sc in args.scenarios:
        t0 = time.time()
        out = run_model(sc, published=args.published)
        fn = f'hs2015_{sc}_{tag}.csv'
        write_csv(out, fn)
        print(f"\n{sc} ({tag}): {SCENARIOS[sc]['description']}  [{time.time() - t0:.1f} s -> {fn}]")
        print(f"{'age':>6} {'T':>6} {'pCO2':>7} {'Mg':>6} {'Ca':>6} {'Mg/Ca':>6} {'d26Mg_f':>8}")
        for i in range(0, len(out['age_Ma']), 15):
            print(f"{out['age_Ma'][i]:6.1f} {out['T_C'][i]:6.2f} {out['pCO2_ppm'][i]:7.1f} "
                  f"{out['Mg_mM'][i]:6.2f} {out['Ca_mM'][i]:6.2f} {out['MgCa'][i]:6.3f} "
                  f"{out['d26Mg_foram'][i]:8.3f}")
