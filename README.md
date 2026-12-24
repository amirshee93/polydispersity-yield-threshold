# Polydispersity sets the yield threshold as activity carries it from glass to jamming

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25374130.svg)](https://doi.org/10.5281/zenodo.25374130)

Simulation, analysis and figure code, with the processed data, for the manuscript

> **Polydispersity sets the yield threshold as activity carries it from glass to jamming**
> Amir Shee and Haicen Yue
> Department of Physics, University of Vermont, Burlington, Vermont 05405, USA

The manuscript reports three-dimensional simulations of sheared active Brownian mixtures of small and large particles
across the plane of composition and size ratio. It studies how the size distribution sets the yield threshold density,
how activity carries this threshold from the thermal glass transition to beyond athermal jamming, and how rigidity
inside the resulting fluid window depends on the load-bearing backbone.

This version (v1.1) matches the submitted manuscript: main-text Figs. 1-6, Appendices A-E with Figs. 7 and 8,
Tables I and II, and the Supplemental Material with Sections I-V, Figs. S1-S6 and Tables S1 and S2.

## Repository layout

```
simulations/          HOOMD-blue scripts available for the simulations (see "Simulation scripts" below)
  initialization/       initial configurations of the four-species mixtures (active and passive, fixed-PDI series)
  zero_shear_alpha2/    zero-shear simulations and the non-Gaussian parameter alpha_2(t)
  athermal_jamming_FIRE/  athermal jamming density phi_J^ath by FIRE minimization and bisection in phi
analysis/             per-mixture onset shifts (SI Fig. S4), the cage-energy balance of Appendix E, and the numerical tables
figures/              one folder per figure with the plotting scripts
  fig1 ... fig6         main-text Figs. 1-6
  fig7, fig8            Appendix B Fig. 7 (fig_appB) and Appendix E Fig. 8 (fig_appE)
  figs4                 Supplemental Material Fig. S4 (with style.py, shared with the earlier Fig. 6 script)
data/                 processed data read by the scripts
  shared/               inputs used by several figures (see data/README.md)
  fig6/, figs4/         inputs of Fig. 6 and SI Fig. S4
  tables/               stored numerical tables of earlier versions, kept for reference
  alpha2_nonGaussian/   alpha_2(t) curves from the zero-shear simulations
  fire_phiJ_vs_Lambda.csv  FIRE jamming densities of the mixtures
manuscript_figures/   the figures as they appear in the submitted manuscript, for comparison
reproduce_all.py      regenerates the figures that have scripts and compares them with manuscript_figures/
reproduction_status.tsv  result of the last comparison
```

## Requirements

Python 3.10 or newer with the packages listed in `requirements.txt` (numpy, pandas, scipy, matplotlib, Pillow, gsd).
The text in the figures uses Liberation Sans, and the mathematics uses the Computer Modern fonts bundled with matplotlib.
The simulations were performed with HOOMD-blue.

```bash
git clone https://github.com/amirshee93/polydispersity-yield-threshold.git
cd polydispersity-yield-threshold
python3 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
```

## Reproducing the figures and tables

```bash
python3 reproduce_all.py      # writes reproduction_status.tsv
python3 analysis/tables.py    # prints Tables I, II, S1 and S2
```

Each figure can also be regenerated on its own, for example

```bash
cd figures/fig7 && python3 make_fig_appB.py
```

Outputs are written to `figures/<figure>/regen/` or `figures/<figure>/output/`.

### Main text and appendices

| Figure | Content | Script | Reproduction |
|---|---|---|---|
| Fig. 1 | Model system and example states | `figures/fig1/scripts/fig1_new.py` | identical |
| Fig. 2 | Re-entrant solid-fluid-solid crossover | `figures/fig2/scripts/fig2_new.py` (earlier version of the figure) | differs: the submitted figure adds the cage-energy theory boundary and was exported at higher resolution |
| Fig. 3 | Contact-network signatures of the re-entrant crossover | `figures/fig3/scripts/fig3_new.py`, `old_fig2_crops.py` (earlier version of the figure) | differs: the submitted figure has a revised lower row |
| Fig. 4 | Activity amplifies the dependence on composition and size ratio | `figures/fig4/scripts/fig4_panel_e_redraw.py` | close: panel (e) is redrawn with the data points only; 2281 pixels differ, mostly at frame and marker edges |
| Fig. 5 | Activity shifts the yield threshold density beyond athermal jamming | `figures/fig5/fig5_simplified.py`, `panel_f_simplified.py` (earlier version of the figure) | differs: the submitted figure rearranges the density legends of panels (b)-(d) |
| Fig. 6 | Shear-free master curves and the microscopic cage-energy theory | `figures/fig6/fig6.py` (earlier three-panel version) | differs: the submitted figure has five panels |
| Fig. 7 (Appendix B) | Counting rules for the coordination numbers of Fig. 3(b) | `figures/fig7/make_fig_appB.py` | identical |
| Fig. 8 (Appendix E) | Cage-energy balance, with panel (c) computed from the Appendix E equations | `figures/fig8/make_fig_appE.py`, `analysis/cage_theory.py` | identical |

### Supplemental Material

| Figure | Content | Script | Reproduction |
|---|---|---|---|
| Fig. S1 (Sec. I) | Herschel-Bulkley rheology and size-distribution descriptors for main-text Fig. 2 | none included | manuscript PNG only |
| Fig. S2 (Sec. III) | Species-resolved yield stress | none included | manuscript PNG only |
| Fig. S3 (Sec. III) | Size-resolved contact network | none included | manuscript PNG only |
| Fig. S4 (Sec. IV) | Residual dependence of the onset shifts on Lambda | `figures/figs4/delta_phi_vs_lambda.py` | identical; per-mixture onsets from `analysis/permix_onsets.py` |
| Fig. S5 (Sec. IV) | Residual dependence on Lambda at fixed distance from athermal jamming | none included | manuscript PNG only |
| Fig. S6 (Sec. V) | The two free-volume energies where the yield-stress states lie | none included | manuscript PNG only |

"Identical" means that the regenerated PNG and the manuscript PNG have the same size and no differing pixel.
For Figs. 2, 3, 5 and 6 the scripts kept here generate the earlier versions of the figures; the submitted figures
are stored in `manuscript_figures/`.

### Tables

| Table | Content | Source |
|---|---|---|
| Main text, Appendix D, Table I | Parameters of Eq. (1) at each Pe | `data/shared/ws/fig4_alldata/v53/fit_v3_W_hybtie.json`, `derive_v3_W.json` |
| Main text, Appendix E, Table II | Cage-energy onsets (dynamical and thermodynamic forms of the free-volume energy), fitted glass-onset shift, and compressed-contact share | `analysis/cage_theory.py` |
| Supplemental Material, Sec. II, Table S1 | Pairs (alpha, beta) at fixed PDI | computed from the definition of the PDI |
| Supplemental Material, Sec. V, Table S2 | Estimates of the crossover Peclet number | values reported in the manuscript; predicted crossover from `analysis/cage_theory.py` |

Table II computed by `analysis/tables.py` agrees with the manuscript to within 0.0001 in the onset shifts at most entries
and differs by up to 0.0005 at Pe = 15 (thermodynamic form); the compressed-contact shares agree to within 0.03.

## Data

The repository contains processed data only. Raw trajectories are not included. The three pre-shear configurations
in `data/shared/fig1c_snapshots/` (about 60 kB each) are the configurations shown in Figs. 1 and 3.
The data provenance is described in `data/README.md`.

## Simulation scripts

The simulations integrate overdamped active Brownian dynamics with a truncated repulsive Morse potential in HOOMD-blue,
with simple shear imposed by Lees-Edwards boundary conditions.

- `simulations/initialization/`: signac initializers that write the initial configuration of a four-species mixture
  for the active and the passive fixed-PDI series.
- `simulations/zero_shear_alpha2/`: signac-flow driver of the zero-shear simulations, with the Slurm submission
  script and the multi-origin alpha_2 analysis.
- `simulations/athermal_jamming_FIRE/`: FIRE energy minimization with bisection in phi, which gives phi_J^ath
  from the pre-shear configuration `equilibrium.gsd`.

The production driver of the equilibration and simple-shear simulations of the main data set is not included here,
because it is stored with the simulation projects on the computing cluster. The model, parameters and protocol are
given in the manuscript (Appendix A) and in the Supplemental Material.

## Citation

See `CITATION.cff`. Please cite the manuscript when you use this code or data.

## License

MIT; see `LICENSE`.
