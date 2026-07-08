# Learning MPC for the Artificial Pancreas

Extending a pulsatile Zone-MPC for Type 1 Diabetes with data-driven safe sets and value functions (Learning MPC).

Final project for the course **Learning for Dynamics and Control** (A.Y. 2024-2025), Prof. Luigi Glielmo.

---

## 1. Overview

This project bridges two things covered in the course:

1. A **case-study paper** (agreed with the professor):
   Licini, Sonzogni, Abuin, Previdi, Gonzalez, Ferramosca, *"Artificial Pancreas under
   stable pulsatile Model Predictive Control: including the Physical Activity effect,"*
   IEEE CDC 2024. It proposes a pulsatile Zone MPC (pZMPC) for blood-glucose control in
   Type 1 Diabetes, extending an earlier model without Physical Activity (PA):
   Abuin, Rivadeneira, Ferramosca, González, *"Artificial pancreas under stable pulsatile
   MPC: Improving the closed-loop performance,"* Journal of Process Control, 2020.
2. The **Learning MPC (LMPC)** framework from the course notes (Chapters 6-7): sampled
   safe sets and value functions built from historical closed-loop data, used as terminal
   ingredients of an MPC that improves its performance over repeated task iterations.

Neither paper above uses any learning technique -- the project's contribution is to
**recast the glycemic-control problem as an iterative task** (one iteration = a 2-day
block, see Section 4) and to build a Learning MPC on top of the pulsatile Zone-MPC model,
comparing its performance against the original (non-learning) pZMPC baseline.

## 2. Deliverables (per course guidelines)

- A 6-page IEEE-style report (English), documenting the model and the code with a
  one-to-one correspondence between report notation and code variable names.
- A slide deck (~20 slides, max 30).
- This MATLAB codebase.

## 3. Repository structure

All files currently live in a single flat directory, organized by project phase
(see Section 5 for the phase roadmap). Each phase has exactly one `main_phaseX*.m`
script and a set of single-purpose function files it depends on.

### Phase 1 -- Patient model, pulsatile discretization, equilibrium, IOB constants

| File | Description |
|---|---|
| `get_patient_params.m` | Physiological parameters (theta0...theta7) for the virtual patient |
| `build_continuous_model.m` | Continuous-time state-space matrices (7-state model, PA subsystem included) |
| `discretize_pulsatile_model.m` | Pulsatile discretization (Ad, Bdu, Bdr, Bdp, Ed) |
| `compute_pulsatile_equilibrium.m` | Fasting/rest equilibrium pair (us, xs) for a target glycemia |
| `compute_iob_constants.m` | Insulin-On-Board (IOB) constraint design constants |
| `generate_meal_schedule.m` | Builds the 14-day meal (CHO intake) disturbance r(t) |
| `generate_pa_schedule.m` | Builds the 14-day physical activity disturbance p(t) |
| `build_scenario.m` | Combines meals+PA into the full scenario; defines the 2-day "iteration" |
| **`main_phase1.m`** | **Single entry point for Phase 1** -- runs all of the above, saves `phase1_results.mat` |

### Phase 2 -- Baseline pulsatile Zone-MPC (no learning yet)

| File | Description |
|---|---|
| `compute_equilibrium_map.m` | Affine map from the free artificial input ua to the artificial equilibrium (xa, ya) |
| `get_iob_bound_at_time.m` | Selects the day/night IOB bound based on absolute simulation time |
| `build_pzmpc_optimizer.m` | Builds the YALMIP `optimizer` object implementing the pZMPC QP (paper eq. 4) |
| `simulate_pzmpc_closed_loop.m` | Receding-horizon closed-loop simulation loop |
| **`main_phase2.m`** | **Single entry point for Phase 2** -- builds the optimizer, tests it over one iteration (2 days), plots results, saves `phase2_results.mat` |

### Phases 3-8 -- not yet implemented (see roadmap below)

## 4. Key modelling choices

These decisions were made explicitly (and agreed on during the project) and should be
stated clearly in the report:

- **Single virtual patient** (patient 001, parameters from Table I of the CDC 2024 paper),
  to keep the project tractable within the course deadline.
- **State assumed perfectly known** at every time step (no CGM measurement noise, no state
  observer). The original papers use dedicated disturbance observers (ODO/IDO); this
  project omits them to focus on the Learning MPC extension, which is the actual course
  topic. This simplification must be stated explicitly in the report.
- **Rest/fasting equilibrium target O = {xs}**, computed once for x1s = 110 mg/dL
  (roughly centered in the [70,140] mg/dL safety zone), used as the control-invariant
  target set for the Learning MPC of later phases.
- **"Iteration" = a 2-day block** (one workout day + one rest day), not a single day.
  This is necessary because the PA schedule strictly alternates workout/rest days: with
  iteration = 1 day, consecutive iterations would not repeat an identical disturbance
  sequence, violating the "repeated task" assumption underlying the Chapter 6 sampled
  safe set / value function construction. See `build_scenario.m` for details.
- **Physical Activity is included from the start** (not added later as an extension), so
  that results can be compared directly against the "Programmed PA" case of the CDC 2024
  paper (Table II) throughout the project.
- **Pulsatile dosing bookkeeping**: the control input `u(j)` is the ON-pulse insulin rate,
  active only for `dTs` minutes out of every `Ts`-minute sampling interval. Any
  computation of total delivered insulin must multiply by `dTs`, not `Ts` -- an easy
  mistake to make (caught once already, see project notes / git history).
- **IOB constraint formulas** follow Abuin et al. (2020), Section 2.4, with day
  ([6,22)h) and night ([22,6)h) bounds computed from the patient's continuous-equivalent
  basal rate.

## 5. Project roadmap

- [x] **Phase 0** -- Theory: notation mapping (paper <-> LMPC framework), equilibrium derivation, IOB constants
- [x] **Phase 1** -- Model, discretization, equilibrium, IOB constants
- [x] **Phase 1B** -- 14-day meal + PA disturbance scenario (merged into Phase 1)
- [x] **Phase 2** -- Baseline pulsatile Zone-MPC, validated on one iteration (2 days, PA included)
- [ ] **Phase 3** -- Full 14-day / 7-iteration closed-loop simulation with the baseline pZMPC (this becomes SS^0, the seed trajectory for the safe set)
- [ ] **Phase 4** -- Sampled safe set (SS^j) and value function (V^j) construction from closed-loop data
- [ ] **Phase 5** -- Learning MPC: replace the terminal constraint/cost with the learned safe set / value function (convex, lambda-based formulation)
- [ ] **Phase 6** -- Verification (non-increasing iteration cost, recursive feasibility) and comparison: FIT / baseline pZMPC / LMPC
- [ ] **Phase 7** -- Report and slides

## 6. Requirements

- MATLAB (tested with a standard install including `expm`, `sdpvar` support)
- [YALMIP](https://yalmip.github.io/) (optimization modelling layer)
- A QP solver interfaced to YALMIP -- `quadprog` (MATLAB Optimization Toolbox) is used by
  default in `build_pzmpc_optimizer.m`

## 7. How to run

All files must be in the same working directory (or on the MATLAB path).

```matlab
main_phase1.m   % builds model, computes equilibrium/IOB, builds the scenario
                 % -> saves phase1_results.mat

main_phase2.m   % loads phase1_results.mat, builds the pZMPC optimizer,
                 % runs a closed-loop test over 2 days, plots results
                 % -> saves phase2_results.mat
```

Each `main_phaseX.m` script prints sanity checks as it runs (equilibrium residuals,
duty-cycle consistency, meal/PA schedule checks, closed-loop feasibility, performance
metrics). A nonzero `n_infeasible` count from Phase 2 onward signals a
modelling/tuning issue that should be investigated before moving to the next phase.

## 8. References

1. N. Licini, B. Sonzogni, P. Abuin, F. Previdi, A. H. Gonzalez, A. Ferramosca,
   "Artificial Pancreas under stable pulsatile Model Predictive Control: including the
   Physical Activity effect," *2024 IEEE 63rd Conference on Decision and Control (CDC)*,
   Milan, Italy, 2024.
2. P. Abuin, P. S. Rivadeneira, A. Ferramosca, A. H. González, "Artificial pancreas under
   stable pulsatile MPC: Improving the closed-loop performance," *Journal of Process
   Control*, vol. 92, pp. 246-260, 2020.
3. Course notes, *Learning for Dynamics and Control* -- Chapters 6-7: "Learning safe sets
   and value functions" and "MPC with Learned Safe Sets and Lyapunov functions" (LMPC
   synthesis for linear systems).

## 9. Author

Mariachiara Bruno and Giovanni Antonucci
Learning for Dynamics and Control, A.Y. 2024-2025, Prof. Luigi Glielmo
