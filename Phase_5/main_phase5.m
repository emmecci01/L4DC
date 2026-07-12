%% MAIN_PHASE5

clear; clc; close all;

thisFileDir = fileparts(mfilename('fullpath'));

% Load Phase 1 results -- saved into Phase_2-3/.
load(fullfile(thisFileDir, '..', 'Phase_2-3', 'phase1_results.mat'), ...
     'theta', 'dmodel', 'eq', 'iob', 'scenario', 'Ts', 'dTs');

% Load Phase 3 results (baseline pZMPC, full 7-day trajectory, SAME
% random week) -- saved into Phase_4/.
load(fullfile(thisFileDir, '..', 'Phase_4', 'phase3_results.mat'), 'results');
baseline_results = results; clear results;

% Load Phase 4 results (Day 1 FIT + Day 2 LMPC, SS_1, chained state,
% tuning) -- saved into this script's own folder (Phase_4/).
load(fullfile(thisFileDir, 'phase4_results.mat'), 'SS_1', 'fit_iteration', ...
     'results_lmpc', 'x0_day3', 'N', 'Umax', 'Gmin', 'Gmax', 'Ymin', 'Ymax', ...
     'Q', 'R', 'rho_hyper', 'rho_hypo');

fprintf('=== PHASE 5: completing the week (Days 3-7) ===\n\n');

xs = eq.xs;
us = eq.us;
Ti = scenario.samples_per_iteration;   % 288 steps = 1 day
n_days = scenario.n_iterations;         % 7

%% 1. Run Days 3-7, chained, growing the safe set
SS_current = SS_1;
x0_current = x0_day3;

day_results = cell(1, n_days);
% Day 1 (FIT) never solves a QP (open-loop policy), so n_infeasible is
% trivially 0; add it explicitly so day_results{1} has the same fields
% as every other day (needed by the metrics loop below).
day_results{1} = fit_iteration;
day_results{1}.n_infeasible = 0;
day_results{2} = struct('X', results_lmpc.x, 'U', results_lmpc.u, ...
    't', results_lmpc.t, 'n_infeasible', results_lmpc.n_infeasible);

outDir = fullfile(thisFileDir, '..', 'Phase_6');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
outFile = fullfile(outDir, 'phase5_results.mat');

for day = 3:n_days
    idx = ((day-1)*Ti+1) : (day*Ti);
    r_local = scenario.r(idx);
    p_local = scenario.p(idx);

    tic;
    [SS_current, J0, results_day] = run_lmpc_iteration(dmodel, theta.theta4, ...
        N, Umax, Gmin, Gmax, Ymin, Ymax, Q, R, rho_hyper, rho_hypo, ...
        xs, us, SS_current, iob, r_local, p_local, x0_current, Ti);
    elapsed = toc;

    day_results{day} = struct('X', results_day.x, 'U', results_day.u, ...
        't', results_day.t, 'n_infeasible', results_day.n_infeasible);
    x0_current = results_day.x(:, end);   % chain into the next day

    fprintf('Day %d done in %.1f s: J=%.2f, infeasible=%d/%d, CHO=[%.0f %.0f %.0f]g, workout=%d, safe set size=%d\n', ...
        day, elapsed, J0, results_day.n_infeasible, Ti, ...
        scenario.cho_amounts(day,:), scenario.workout_days(day), ...
        SS_current.n_iterations*(Ti+1)+1);

    save(outFile, 'SS_current', 'day_results', 'day', 'n_days');
end

%% 2. Slice the baseline (Phase 3) into the same 7 days
baseline_days = split_into_iterations(baseline_results, scenario);

%% 3. Compute daily metrics for both LMPC week and baseline week
mean_Gm_lmpc = zeros(1,n_days); tight_lmpc = zeros(1,n_days); range_lmpc = zeros(1,n_days);
insulin_lmpc = zeros(1,n_days); infeasible_lmpc = zeros(1,n_days);
mean_Gm_base = zeros(1,n_days); tight_base = zeros(1,n_days); range_base = zeros(1,n_days);
insulin_base = zeros(1,n_days);

for day = 1:n_days
    Gm = day_results{day}.X(1,:);
    mean_Gm_lmpc(day) = mean(Gm);
    tight_lmpc(day)   = 100*mean(Gm>=70 & Gm<=140);
    range_lmpc(day)   = 100*mean(Gm>=70 & Gm<=180);
    insulin_lmpc(day) = sum(day_results{day}.U)*dTs;
    infeasible_lmpc(day) = day_results{day}.n_infeasible;

    Gmb = baseline_days{day}.X(1,:);
    mean_Gm_base(day) = mean(Gmb);
    tight_base(day)   = 100*mean(Gmb>=70 & Gmb<=140);
    range_base(day)   = 100*mean(Gmb>=70 & Gmb<=180);
    insulin_base(day) = sum(baseline_days{day}.U)*dTs;
end

fprintf('\n--- Day-by-day comparison (SAME real week, seed=%d) ---\n', scenario.seed);
fprintf('%-5s %-16s %10s %10s %10s %10s\n', 'Day', 'Controller', 'MeanGm', 'Tight%%', 'Range%%', 'Insulin');
for day = 1:n_days
    ctrl_lmpc = 'FIT/LMPC';
    if day==1, ctrl_lmpc = 'FIT (seed)'; end
    fprintf('%-5d %-16s %10.2f %10.2f %10.2f %10.2f\n', day, ctrl_lmpc, ...
        mean_Gm_lmpc(day), tight_lmpc(day), range_lmpc(day), insulin_lmpc(day));
    fprintf('%-5d %-16s %10.2f %10.2f %10.2f %10.2f\n', day, 'pZMPC (ref)', ...
        mean_Gm_base(day), tight_base(day), range_base(day), insulin_base(day));
end

%% 4. Plots
figure('Name','Phase 5 - Day-by-day comparison over the real week');

subplot(3,1,1);
plot(1:n_days, mean_Gm_base, 'o--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2); hold on;
plot(1:n_days, mean_Gm_lmpc, 'bo-', 'LineWidth', 1.5);
xlabel('Day'); ylabel('Mean glycemia [mg/dL]');
legend('pZMPC baseline','FIT (day1) + LMPC (days 2-7)','Location','best');
title('Mean glycemia per day');
grid on;

subplot(3,1,2);
plot(1:n_days, tight_base, 'o--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2); hold on;
plot(1:n_days, tight_lmpc, 'bo-', 'LineWidth', 1.5);
xlabel('Day'); ylabel('Time in [70,140] [%]');
title('Time in tight range per day');
grid on;

subplot(3,1,3);
bar(1:n_days, infeasible_lmpc, 'FaceColor', [0.20 0.45 0.70]);
xlabel('Day'); ylabel('Infeasible steps (out of 288)');
title('LMPC infeasible QP solves per day: region-of-attraction growth (Sec. 7.2)');
grid on;

%% 5. Final save
save(outFile, 'SS_current', 'day_results', 'baseline_days', ...
     'mean_Gm_lmpc', 'tight_lmpc', 'range_lmpc', 'insulin_lmpc', 'infeasible_lmpc', ...
     'mean_Gm_base', 'tight_base', 'range_base', 'insulin_base', 'n_days');
fprintf('\nPhase 5 results saved to %s\n', outFile);
fprintf('=== PHASE 5 complete ===\n');