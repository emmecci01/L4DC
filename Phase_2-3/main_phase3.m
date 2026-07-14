%% MAIN_PHASE3
% Same as main_phase2.m, but with the closed-loop simulation extended
% from one iteration (1 day) to the full 7-day scenario.

clear; clc; close all;

%% 1. Load Phase 1 results
thisFileDir = fileparts(mfilename('fullpath'));
load(fullfile(thisFileDir, 'phase1_results.mat'));   % loads: theta, model,
    % dmodel, eq, iob, x1_target, Ts, dTs, CHOub, tau, scenario

fprintf('=== PHASE 3: baseline pZMPC ===\n\n');

%% 2. Build the pZMPC optimizer (same tuning as the paper, Section V)
N = 72;              % control horizon: 6 hours / Ts = 72 steps
Umax = 15;            % [U/min]
Gmin = 54; Gmax = 300; % hard glycemia bounds [mg/dL]
Ymin = 80; Ymax = 150; % soft target-zone bounds [mg/dL]
Q = 1;
R = 100;
rho_hyper = 1e6;      % penalty weight for hyperglycemia slack
rho_hypo  = 1e9;      % penalty weight for hypoglycemia slack (>> rho_hyper)

fprintf('Building pZMPC optimizer (N=%d, Q=%g, R=%g, rho_hyper=%.0e, rho_hypo=%.0e)...\n', ...
    N, Q, R, rho_hyper, rho_hypo);
[opt, vars] = build_pzmpc_optimizer(dmodel, theta.theta4, N, Umax, ...
    Gmin, Gmax, Ymin, Ymax, Q, R, rho_hyper, rho_hypo);
fprintf('Optimizer built.\n\n');

%% 3. Closed-loop simulation over the full scenario (7 days = 2016 steps)
n_steps = scenario.samples_per_iteration * scenario.n_iterations;   % 2016 steps = 7 days
x0 = eq.xs;   % start from the rest equilibrium computed in Phase 1

fprintf('Running closed-loop simulation over %d steps (%.1f days)...\n', ...
    n_steps, n_steps*Ts/1440);
results = simulate_pzmpc_closed_loop(dmodel, opt, iob, scenario, x0, N, n_steps);
fprintf('Simulation complete. Infeasible steps: %d / %d\n\n', ...
    results.n_infeasible, n_steps);

%% 4. Basic performance indicators (over the full 14-day simulation)
Gm = results.x(1, :);   % glycemia trajectory (includes initial state)

time_in_tight   = 100 * mean(Gm >= 80 & Gm <= 150);
time_in_range   = 100 * mean(Gm >= 80 & Gm <= 180);
time_above_180  = 100 * mean(Gm > 180);
time_below_80   = 100 * mean(Gm < 80);
time_below_54   = 100 * mean(Gm < 54);
total_insulin   = sum(results.u) * dTs;   % [U] over the simulated horizon

fprintf('--- Performance over the full 7-day scenario ---\n');
fprintf('Mean glycemia        = %.2f mg/dL\n', mean(Gm));
fprintf('Time in [80,150]     = %.2f %%\n', time_in_tight);
fprintf('Time in [80,180]     = %.2f %%\n', time_in_range);
fprintf('Time > 180 mg/dL     = %.2f %%\n', time_above_180);
fprintf('Time < 80  mg/dL     = %.2f %%\n', time_below_80);
fprintf('Time < 54  mg/dL     = %.2f %%\n', time_below_54);
fprintf('Total insulin        = %.2f U\n\n', total_insulin);

%% 5. Plots
figure('Name','Phase 3 - Baseline pZMPC (full 7-day scenario)');

subplot(2,1,1);
plot(results.t/60, Gm, 'b-', 'LineWidth', 1.2); hold on;
yline(80, 'g--'); yline(150, 'g--');
xlabel('Time [h]'); ylabel('Glycemia [mg/dL]');
title('Blood glucose - baseline pZMPC, full 7-day scenario (with PA)');
grid on;

subplot(2,1,2);
stairs(results.t(1:end-1)/60, results.u, 'r-', 'LineWidth', 1.2);
xlabel('Time [h]'); ylabel('Insulin [U/min]');
title('Pulsatile insulin infusion');
grid on;

%% 6. Save results (these trajectories will seed the safe set in Phase 4)
outDir = fullfile(thisFileDir, '..', 'Phase_4');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
outFile = fullfile(outDir, 'phase3_results.mat');
save(outFile, 'N', 'Umax', 'Gmin', 'Gmax', ...
     'Ymin', 'Ymax', 'Q', 'R', 'rho_hyper', 'rho_hypo', 'results', ...
     'time_in_tight', 'time_in_range', 'time_above_180', ...
     'time_below_80', 'time_below_54', 'total_insulin');
fprintf('Phase 3 results saved to %s\n', outFile);
fprintf('=== PHASE 3 complete ===\n');
