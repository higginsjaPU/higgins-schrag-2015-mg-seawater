# Higgins & Schrag (2015) seawater Mg/Ca box model

<!-- DOI badge goes here once the repository is connected to Zenodo and a release is made -->

> Higgins, J.A. & Schrag, D.P. (2015). The Mg isotopic composition of
> Cenozoic seawater: evidence for a link between Mg-clays, seawater Mg/Ca,
> and climate. *EPSL* 416, 73–81. doi:10.1016/j.epsl.2015.01.003

The original MATLAB survives, and it produced Figures 3 and 5 and Table 1.
It is kept unmodified in `matlab/original/`, with a corrected copy in
`matlab/corrected/` and a line-by-line Python port. The model is the two-box
carbon, alkalinity, Ca and Mg cycle of SI section S2. The Python matches the
MATLAB to 0.034% in Mg/Ca. The full record is in
[notes/details.md](notes/details.md).

## Results

| | corrected code | archived code | paper |
|---|---|---|---|
| Figure 5, δ²⁶Mg, rms against the drawn curve | 0.031‰ | 0.035‰ | |
| Figure 5, present-day Mg/Ca | 4.89 | 4.22 | ~5 |
| Figure 3, δ²⁶Mg rms, four scenarios | 0.06–0.14‰ | | |
| Table 1, present-day fluxes inside the ranges | 8 of 12 | | |

The drawn Mg/Ca of Figure 5 matches the corrected code, not the archived one.

**Not reproduced:**

- Four present-day fluxes fall outside the ranges of Table 1. The table was revised from the literature nine minutes after the last model run was saved.
- Seawater [Mg] runs about 2.5 mM below the drawn curve of Figure 5.
- Two flux panels of Figure 3 (marine clays and silicate weathering) cannot be produced from the archived forcings.

## Errors in the archived code

Fixed in `matlab/corrected/` and in the Python by default. `--published` runs the code as archived.

1. The clay sink in the Mg isotope budget is scaled down by [Mg] (Figure 5 δ²⁶Mg, 0.07–0.10‰).
2. The low-T Sr exchange mixes two forms of the flux, which gives seawater ⁸⁷Sr/⁸⁶Sr of 0.60–0.67 and moves Mg/Ca by up to 14%.
3. The Ca isotope source uses the wrong flux (no effect).
4. The dolomite scenario of Figure 3 uses the sensitivity value ε = 1, not the published ε = 2.
5. A plotted flux uses 3e13 kg/yr where the model uses 2.75e13.
6. `ode15s` runs without its options, at a tolerance of 1e-3.
7. The best case uses ε(clay) = −0.5‰, not the −0.7‰ of Table 1.

The code also departs from the SI in ways that are kept, because they made the
figures. For example, it buries Mg in non-dolomite carbonate, which the SI
says is neglected.

## Running it

Needs numpy, scipy and matplotlib.

```
cd python
python hs2015_boxmodel.py               # all five runs, corrected
python hs2015_boxmodel.py --published   # as archived
python plot_fig5.py
pytest ../tests
```

The pore-fluid model of SI section S3 is the Higgins & Schrag (2012) code,
published separately.
