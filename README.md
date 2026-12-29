# Swelling films

Numerical companion to *How film width and observation time govern stress feedback in swelling films*.

The plane-strain model describes a small-strain swelling strip with a free side and a spring or clamped base. The main observable is a difference of spectral contrasts, Y = (S_0.20,19 − S_0.20,1) − (S_0.10,19 − S_0.10,1). Each S is the maximum of the paired central stress difference OFF minus ON during rest. A zero of Y does not imply a stress sign change.

## Reproduction

Run from the repository root with Python 3.12 and a fresh virtual environment.

    python -m pip install -r requirements.txt
    python reproduce.py

This checks central peaks for 348 initial pairs, 24 prediction pairs and 156 local pairs, then regenerates Figures 1–9 under output/ from the archived data. No full sweep is launched. Figure names in order are Geometry, Mesh, Verification, Fig1_window, Fig2_timing, Fig3_flux, Fig4_fields, Prediction and Critical_width. The older internal filenames are retained. limits.py computes the separate and additive extrapolations.

For an optional finite element replay of one pair use python replay.py initial 0, python replay.py prediction 0 or python replay.py local 0. Row indices are zero-based in inventory.csv, test_pairs.csv and checked_pairs.csv, respectively. Each replay solves both feedback settings and can take several minutes. The modules solver_fields.py, solver_flux.py and local_solver.py cover the basic, flux and patch-aligned calculations. reference.py contains the independent one-dimensional finite volume formulation. Its defaults describe the capacitance reference state. For the constrained comparison set b=0.20, a=1-b and gamma=8.314462618*298.15/(KT*Cs) with KT=2*E*V**2/(9*(1-nu)*b). See data/roller.csv for n, step, FE peak, FV peak and absolute percentage difference.

## Data

See data/README.txt for units and the case inventory. Files data/initial_*.npz and data/local_*.npz group central axial patch stresses in kPa by time step. Arrays rows, central and time give the CSV indices, stresses [case, OFF/ON, step] and scaled time since shutoff. prediction_histories/ holds hist arrays [OFF/ON, step, quantity] with time and central stress in columns 0 and 5. fields/ contains selected mesh, stress, concentration, memory and flux arrays for plotting rather than a full archive of every field. Array filenames there specify half-width, stiffness, insertion time, spectrum ratio, coupling, resolution and step. K=0 denotes the clamp.

The solver builds on the [earlier fixed-width implementation](https://github.com/ChiaMingChang1217/swelling-film-stress-reversal/tree/4922e5213bcaed96890d0e79caa95afee707a5f8). This study varies width and chemical tangent at fixed insertion time. The strong coupling settings are hypothetical. The empirical power law concerns the first crossing only. The additive extrapolation is a sensitivity estimate, not a confidence bound.
