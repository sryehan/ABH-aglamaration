# Particle agglomeration and slow sound in ducted acoustic black holes (ABH)

New version, December 2026. **Everything is MATLAB** (it also runs in GNU Octave; no toolbox). The January 2026 codes (`final_12*.m`, `datas_agla.tex`) are kept for reference and are superseded.

| Folder | Content |
|---|---|
| `code/` | Solvers, run scripts and `plot_figures.m` |
| `res/` | Small result files. The larger ones (`agg/`, `open/`, `gap.mat`, `map*.mat`) are made by `run_2`, `run_4`, `run_7` and `run_10` |

## Start here

```matlab
cd code
demo_quick          % two-minute check
run_all             % computes everything (several hours) and draws the figures into ../figures
plot_figures(9)     % one figure only
```

## Figures

| No. | Shows | Results from |
|---|---|---|
| 1, 2 | Slow wave with flow; the three open geometries | theory |
| 3, 5 | Reflection, transmission, dissipation | `run_1_spectra` |
| 4 | Time domain against harmonic solver | `run_5_fdtd` |
| 6 | Pressure snapshots (`jet`) | `run_8_snapshots` |
| 7, 8 | Phase speed at 0 and 20 m/s; pressure maps | `run_2_axis` |
| **9** | **Agglomeration in the open silencers** | `run_10_open_pipe`, `run_7_agglomeration` |
| 10 | Hilbert-curve (fractal) cavities | `run_9_fractal` |
| 11-15 | Appendix: converging ABH, particles grouping step by step | `run_2`, `run_4`, `run_7`, `run_8` |
| 16-20 | Extra, not in the paper | `run_3`, `run_4`, `run_6` |

## Main functions

`abh_params` geometry and flow; `abh_geometry` cell mask, slits or Hilbert curves; `abh_fdfd` harmonic solver; `abh_fdtd` time-domain solver; `abh_beta` phase speed and beta = |U - c|/|u|; `local_k` dispersion relation; `track_particles` tracking with Stokes drag only; `agglomerate` two particles merge only when their surfaces touch (no attraction).

## Limits

Linear acoustics, two-dimensional, uniform channel flow, no turbulence. Every contact is assumed to stick, so the agglomeration values are upper bounds.
