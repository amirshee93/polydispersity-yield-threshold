# data/

Processed data read by the figure and analysis scripts. All paths in the scripts are relative to the repository.

| Path | Content | Used by |
|---|---|---|
| `shared/Fixed_Density/data/` | Composition grid at phi = 0.69, Pe = 10, N = 1000: stress fluctuation statistics, stress PDFs at the lowest shear rate, yield stresses | Figs. 2, 3 |
| `shared/Fixed_Density/LargeN/` | Same grid at N = 8000 | Fig. 2, Fig. S1 |
| `shared/fig1c_snapshots/` | Three pre-shear configurations (single GSD frames) shown in the snapshots | Figs. 1, 3 |
| `shared/ws/fig4_alldata/v52/` | Yield-stress (`yield_v52.csv`) and flow-curve (`flow_v52.csv`) tables of the 26 mixtures at Pe = 0-15 | Figs. 4, 5; Tables I, S2; `analysis/permix_onsets.py` |
| `shared/ws/fig4_alldata/v53/` | Joint-fit parameters (`fit_v3_W_hybtie.json`), bootstrap uncertainties and derived quantities (`derive_v3_W.json`, `boot_v3_W_*.json`), shear-free per-state quantities (`figs5/`), power-law fit (`figs8/`) | Figs. 5, 6, S5, S8, S9; Table I |
| `shared/ws/yue_switch_20261125/wiese/` | Yield stresses of Wiese et al. (2023) extracted from their Fig. 5(b) | Fig. 5(e) |
| `shared/ws/fig2fit/`, `shared/ws/zscaling_20261115/` | Contact-network and backbone-coordination tables, including quenched packings | Fig. S6 |
| `shared/ws/si_update_20261215/` | Flow curves of the phi = 0.69, Pe = 10 grid extracted from the finished shear simulations, and the Herschel-Bulkley fit module | Fig. S7(a-d) |
| `shared/ws/kT1e5_equil_check/runs/` | Energy, pressure and contact number during preparation of passive mixtures | Fig. S7(e,f) |
| `shared/ws/overleaf_20261210/fig3.png`, `shared/ws/overleaf_snapshot_20261214/` | Raster bases from which Figs. 4, S2 and S3 are assembled | Figs. 4, S2, S3 |
| `fig6/` | Backbone coordination z_bb^D (contact tolerance 1.02) of the pre-shear configurations, per configuration | Fig. 6(b) |
| `figs9/` | Per-mixture glass and jamming onset shifts, their slopes in Lambda, and the per-mixture glass thresholds | Fig. S9 |
| `tables/` | Stored Table II values and master curves (Fig. 6(c)), and stored Table S2 fits | Tables II, S2 |
| `alpha2_nonGaussian/` | Non-Gaussian parameter alpha_2(t), averaged over five independent realizations | Fig. S4 |
| `fire_phiJ_vs_Lambda.csv` | Athermal jamming density from FIRE minimization for each mixture | phi_J^ath(Lambda) |

Sheared results are averaged over up to five independent realizations. The simulations were performed on the
Vermont Advanced Computing Cluster (VACC).
