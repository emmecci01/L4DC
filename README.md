# Pulsatile Zone MPC and Learning MPC for Closed-Loop Glycemic Control

MATLAB implementation of a baseline pulsatile Zone Model Predictive Control (pZMPC) for artificial-pancreas insulin delivery, extended with a Learning MPC (LMPC) that replaces the analytical terminal ingredient with a terminal set/cost learned online from a sampled safe set. Based on Abuin et al. (2020, *Journal of Process Control*), Licini et al. (2024, *IEEE CDC*), and the course's Learning MPC theory (safe sets, cost-to-go, convex LMPC).

Full theory, formulas, and results are documented in `report.tex` / `L4DC_Report.pdf`.

## Requirements

- MATLAB (tested with the toolboxes below)
- [YALMIP](https://yalmip.github.io/) (vendored in `yalmip/`)
- A QP solver compatible with YALMIP (`quadprog`, MATLAB Optimization Toolbox)

## Repository structure

```
Phase_1/     Patient model, pulsatile discretization, equilibrium, scenario generation
Phase_2-3/   Baseline pZMPC: single-day sanity check (2) and full 7-day run (3)
Phase_4/     LMPC setup: sampled safe set, FIT seed day + first LMPC iteration
Phase_5/     LMPC training week: days 3-7, growing safe set
Phase_6/     Full-week comparison (pZMPC vs LMPC) and generalization test on an unseen week
yalmip/      Vendored YALMIP toolbox
```

Each phase folder contains a `main_phaseN*.m` entry point plus its supporting functions, and saves its results to a `.mat` file consumed by the next phase.

## Running

Run the `main_*.m` scripts in order, each from its own folder (they load the previous phase's `.mat` output by relative path):

1. `Phase_1/main_phase1.m` — builds the patient model, discretizes it, computes the equilibrium and IOB constants, generates the randomized meal/PA scenario.
2. `Phase_2-3/main_phase2.m` — baseline pZMPC, 1-day sanity check.
3. `Phase_2-3/main_phase3.m` — baseline pZMPC, full 7-day closed-loop run.
4. `Phase_4/main_phase4.m` — FIT seed trajectory (day 1) + first LMPC iteration (day 2).
5. `Phase_5/main_phase5.m` — LMPC over days 3-7, safe set grown day by day.
6. `Phase_6/main_phase6_compare.m` — day-by-day and full-week comparison, pZMPC vs LMPC.
7. `Phase_6/main_phase6_generalize.m` — freezes the learned safe set and tests it on a new, unseen week.

The patient used (1, 3, or 8) is set in `Phase_1/get_patient_params.m`.

## Results

On the reference patient, the frozen LMPC keeps blood glucose in the tight [80,150] mg/dL zone 100% of the time on a previously unseen week, with zero infeasible solves, against ~79-91% for a freshly-run, memoryless pZMPC baseline using the same model and tuning. See `report.tex` for full results, including cross-patient validation.

## Authors

Giovanni Antonucci, Mariachiara Bruno — DIETI, Università degli Studi di Napoli Federico II
*Learning for Dynamics and Control*, Prof. Luigi Gliemo, A.A. 2025/2026
