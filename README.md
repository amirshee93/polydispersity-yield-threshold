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

## Repository layout

```
simulations/          HOOMD-blue scripts available for the simulations (see "Simulation scripts" below)
  initialization/       initial configurations of the four-species mixtures (active and passive, fixed-PDI series)
  zero_shear_alpha2/    zero-shear simulations and the non-Gaussian parameter alpha_2(t) of SI Fig. S4
  athermal_jamming_FIRE/  athermal jamming density phi_J^ath by FIRE minimization and bisection in phi
analysis/             per-mixture onset shifts (SI Fig. S9) and the numerical tables
figures/              one folder per figure with the plotting scripts
  fig1 ... fig6         main-text Figs. 1-6
  figs1 ... figs9       Supplemental Material Figs. S1-S9
  style.py              shared style of Figs. 6 and S9 (sans-serif text, Computer Modern math)
data/                 processed data read by the scripts
  shared/               inputs used by several figures (see data/README.md)
  fig6/, figs9/         inputs of Fig. 6 and SI Fig. S9
  tables/               stored numerical tables
  alpha2_nonGaussian/   alpha_2(t) curves of SI Fig. S4
  fire_phiJ_vs_Lambda.csv  FIRE jamming densities of the mixtures
manuscript_figures/   the figures as they appear in the manuscript, for comparison
reproduce_all.py      regenerates the figures and compares them with manuscript_figures/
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
python3 analysis/tables.py    # prints the four numerical tables
```

Each figure can also be regenerated on its own, for example

```bash
cd figures/fig2/scripts && python3 fig2_new.py
```

Outputs are written to `figures/<figure>/regen/` or `figures/<figure>/output/`.

| Figure | Content | Script | Reproduction |
|---|---|---|---|
| Fig. 1 | Model system and example states | `figures/fig1/scripts/fig1_new.py` | identical |
| Fig. 2 | Re-entrant solid-fluid-solid crossover | `figures/fig2/scripts/fig2_new.py` | identical |
| Fig. 3 | Contact-network signatures of the re-entrant crossover | `figures/fig3/scripts/fig3_new.py`, `old_fig2_crops.py` | identical; the lower row is assembled from `figures/fig3/data/old_fig2_overleaf_raster.png` |
| Fig. 4 | Activity amplifies the dependence on composition and size ratio | `figures/fig4/scripts/fig4_panel_e_redraw.py` | identical; panel (e) is drawn over the raster base `data/shared/ws/overleaf_20261210/fig3.png` |
| Fig. 5 | Activity shifts the yield threshold density beyond athermal jamming | `figures/fig5/fig5_simplified.py`, `panel_f_simplified.py` | identical |
| Fig. 6 | Shear-free master curves and the free-volume and force-balance description | `figures/fig6/fig6.py` | identical |
| Fig. S1 | Herschel-Bulkley rheology and size-distribution descriptors | none available | manuscript PNG only |
| Fig. S2 | Species-resolved yield stress | `figures/figs2/scripts/figs2_new.py`, `edit_figs2.py` | identical; assembled from earlier figure rasters |
| Fig. S3 | Size-resolved contact network | `figures/figs3/scripts/figs3_new.py` | identical; assembled from earlier figure rasters |
| Fig. S4 | Non-Gaussian parameter alpha_2(t) | none available | manuscript PNG only; the alpha_2(t) curves are in `data/alpha2_nonGaussian/` |
| Fig. S5 | Shear-free signatures of the two solid regimes | `figures/figs5/figs5.py`, `trim_figs5.py` | 2574 pixels differ (maximum channel difference 24), at the edges of the shaded regions |
| Fig. S6 | Backbone coordination at finite temperature and after quenching | `figures/figs6/scripts/figs6.py` | identical |
| Fig. S7 | Shear-rate window of the composition grid, and preparation | `figures/figs7/scripts/figs7.py` | identical |
| Fig. S8 | Glass-onset shift versus active energy | `figures/figs8/scripts/figs8.py` | identical |
| Fig. S9 | Residual dependence of the onset shifts on Lambda | `figures/figs9/delta_phi_vs_lambda.py` | identical; per-mixture onsets from `analysis/permix_onsets.py` |

"Identical" means that the regenerated PNG and the manuscript PNG have the same size and no differing pixel.

| Table | Content | Source |
|---|---|---|
| Main text, Table I | Parameters of Eq. (1) at each Pe | `data/shared/ws/fig4_alldata/v53/fit_v3_W_hybtie.json`, `derive_v3_W.json` |
| Main text, Table II | Free-volume line, force-balance line and weighted onset | `data/tables/fig6c_theory_vs_measured.csv` |
| Supplemental Material, Table S1 | Pairs (alpha, beta) at fixed PDI | computed from the definition of the PDI |
| Supplemental Material, Table S2 | Crossover-form fits to the flow curves | refitted from `data/shared/ws/fig4_alldata/v52/flow_v52.csv`, stored in `data/tables/flow_curve_crossover_fits.csv` |

## Data

The repository contains processed data only. Raw trajectories are not included. The three pre-shear configurations
in `data/shared/fig1c_snapshots/` (about 60 kB each) are the configurations shown in Figs. 1 and 3.
The data provenance is described in `data/README.md`.

## Simulation scripts

The simulations integrate overdamped active Brownian dynamics with a truncated repulsive Morse potential in HOOMD-blue,
with simple shear imposed by Lees-Edwards boundary conditions.

- `simulations/initialization/`: signac initializers that write the initial configuration of a four-species mixture
  for the active and the passive fixed-PDI series.
- `simulations/zero_shear_alpha2/`: signac-flow driver of the zero-shear simulations used for alpha_2(t),
  with the Slurm submission script and the multi-origin alpha_2 analysis.
- `simulations/athermal_jamming_FIRE/`: FIRE energy minimization with bisection in phi, which gives phi_J^ath
  from the pre-shear configuration `equilibrium.gsd`.

The production driver of the equilibration and simple-shear simulations of the main data set is not included here,
because it is stored with the simulation projects on the computing cluster. The model, parameters and protocol are
given in the manuscript (Appendix A) and in the Supplemental Material (Sec. I).

## Citation

See `CITATION.cff`. Please cite the manuscript when you use this code or data.

## License

MIT; see `LICENSE`.
