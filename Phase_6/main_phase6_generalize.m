%% MAIN_PHASE6_GENERALIZE
%
% Phase 6b of the project: GENERALIZATION TEST. The safe set learned
% during the training week (seed=42, Phases 5) is FROZEN (no further
% growth) and evaluated on a brand-new, previously UNSEEN random week
% (a different seed), to check whether the LMPC learned something
% genuinely useful about the system's dynamics, or merely "memorized"
% specific states from the training week -- analogous to a train/test
% split in machine learning.
% For a fair reference, the pZMPC baseline is ALSO simulated fresh on
% this same new test week (it needs no "training", being memoryless).

clear; clc; close all;

thisFileDir = fileparts(mfilename('fullpath'));

load(fullfile(thisFileDir, '..', 'Phase_2-3', 'phase1_results.mat'), ...
     'theta', 'dmodel', 'eq', 'iob', 'Ts');

load(fullfile(thisFileDir, 'phase5_results.mat'), 'SS_current');

% Tuning parameters (same values used throughout the project; loaded from
% Phase 4's saved results rather than retyped, to avoid any mismatch).
load(fullfile(thisFileDir, '..', 'Phase_5','phase4_results.mat'), 'N', 'Umax', 'Gmin', ...
     'Gmax', 'Ymin', 'Ymax', 'Q', 'R', 'rho_hyper', 'rho_hypo');

fprintf('=== PHASE 6b: generalization test on an unseen week ===\n\n');

xs = eq.xs;
us = eq.us;

%% 1. Build a NEW, unseen 7-day test scenario (different seed)
test_seed = 123;   % must differ from the training seed (42)
n_days = 7;
scenario_test = build_scenario(n_days, Ts, test_seed);
Ti = scenario_test.samples_per_iteration;

fprintf('Test scenario built with seed=%d (training used seed=42)\n', test_seed);
fprintf('Test week CHO amounts:\n'); disp(scenario_test.cho_amounts);
fprintf('Test week workout days: %s\n\n', mat2str(scenario_test.workout_days));

%% 2. Freeze the trained safe set and build the LMPC optimizer ONCE
pooled_frozen = get_pooled_safe_set(SS_current, SS_current.n_iterations);
fprintf('Frozen safe set: %d points (from the full training week)\n', pooled_frozen.M);

[opt_lmpc, ~] = build_lmpc_optimizer(dmodel, theta.theta4, N, Umax, ...
    Gmin, Gmax, Ymin, Ymax, Q, R, rho_hyper, rho_hypo, xs, us, ...
    pooled_frozen.X, pooled_frozen.J);
fprintf('Frozen LMPC optimizer built (reused for all 7 test days, no rebuilding).\n\n');

%% 3. Simulate the LMPC, chained, over the 7 test days (SS NOT updated)
x0_current = xs;
test_lmpc_days = cell(1, n_days);

for day = 1:n_days
    idx = ((day-1)*Ti+1):(day*Ti);
    r_local = scenario_test.r(idx);
    p_local = scenario_test.p(idx);

    tic;
    results_day = simulate_lmpc_closed_loop(dmodel, opt_lmpc, iob, ...
        r_local, p_local, x0_current, N, Ti);
    elapsed = toc;

    test_lmpc_days{day} = struct('X', results_day.x, 'U', results_day.u, ...
        't', results_day.t, 'n_infeasible', results_day.n_infeasible);
    x0_current = results_day.x(:, end);

    fprintf('Test day %d done in %.1f s: infeasible=%d/%d, CHO=[%.0f %.0f %.0f]g, workout=%d\n', ...
        day, elapsed, results_day.n_infeasible, Ti, ...
        scenario_test.cho_amounts(day,:), scenario_test.workout_days(day));
end
fprintf('\n');

%% 4. Simulate the pZMPC baseline fresh on the SAME test scenario
[opt_pzmpc, ~] = build_pzmpc_optimizer(dmodel, theta.theta4, N, Umax, ...
    Gmin, Gmax, Ymin, Ymax, Q, R, rho_hyper, rho_hypo);

fprintf('Running pZMPC baseline on the test week...\n');
results_pzmpc_test = simulate_pzmpc_closed_loop(dmodel, opt_pzmpc, iob, ...
    scenario_test, xs, N, n_days*Ti);
fprintf('Baseline complete. Infeasible steps: %d / %d\n\n', ...
    results_pzmpc_test.n_infeasible, n_days*Ti);

test_baseline_days = split_into_iterations(results_pzmpc_test, scenario_test);

%% 5. Day-by-day metrics comparison
mean_Gm_lmpc = zeros(1,n_days); tight_lmpc = zeros(1,n_days); range_lmpc = zeros(1,n_days);
insulin_lmpc = zeros(1,n_days); infeasible_lmpc = zeros(1,n_days);
mean_Gm_base = zeros(1,n_days); tight_base = zeros(1,n_days); range_base = zeros(1,n_days);
insulin_base = zeros(1,n_days);

for day = 1:n_days
    Gm = test_lmpc_days{day}.X(1,:);
    mean_Gm_lmpc(day) = mean(Gm);
    tight_lmpc(day)   = 100*mean(Gm>=70 & Gm<=140);
    range_lmpc(day)   = 100*mean(Gm>=70 & Gm<=180);
    insulin_lmpc(day) = sum(test_lmpc_days{day}.U);
    infeasible_lmpc(day) = test_lmpc_days{day}.n_infeasible;

    Gmb = test_baseline_days{day}.X(1,:);
    mean_Gm_base(day) = mean(Gmb);
    tight_base(day)   = 100*mean(Gmb>=70 & Gmb<=140);
    range_base(day)   = 100*mean(Gmb>=70 & Gmb<=180);
    insulin_base(day) = sum(test_baseline_days{day}.U);
end

fprintf('--- Test week day-by-day comparison (UNSEEN week, seed=%d) ---\n', test_seed);
fprintf('%-5s %-14s %10s %10s %10s\n', 'Day', 'Controller', 'MeanGm', 'Tight%%', 'Infeasible');
for day = 1:n_days
    fprintf('%-5d %-14s %10.2f %10.2f %10d\n', day, 'LMPC (frozen)', ...
        mean_Gm_lmpc(day), tight_lmpc(day), infeasible_lmpc(day));
    fprintf('%-5d %-14s %10.2f %10.2f %10s\n', day, 'pZMPC (ref)', ...
        mean_Gm_base(day), tight_base(day), '-');
end

%% 6. Plots: full-week continuous comparison + day-by-day trend
[X_lmpc_full, U_lmpc_full, t_full] = concat_days(test_lmpc_days, Ts);
[X_base_full, ~, ~] = concat_days(test_baseline_days, Ts);

figure('Name','Phase 6b - Generalization test on an unseen week');

subplot(3,1,1);
plot(t_full/60, X_base_full(1,:), '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.1); hold on;
plot(t_full/60, X_lmpc_full(1,:), 'b-', 'LineWidth', 1.2);
yline(70,'g--'); yline(140,'g--');
xlabel('Time [h]'); ylabel('Glycemia [mg/dL]');
legend('pZMPC baseline (test week)','Frozen LMPC (test week)','Location','best');
title('Glycemia on an UNSEEN week -- generalization test');
grid on;

subplot(3,1,2);
plot(1:n_days, tight_base, 'o--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2); hold on;
plot(1:n_days, tight_lmpc, 'bo-', 'LineWidth', 1.5);
xlabel('Day'); ylabel('Time in [70,140] [%]');
title('Time in tight range per day (test week)');
grid on;

subplot(3,1,3);
bar(1:n_days, infeasible_lmpc, 'FaceColor', [0.20 0.45 0.70]);
xlabel('Day'); ylabel('Infeasible steps (out of 288)');
title('Frozen LMPC infeasible QP solves per day (test week)');
grid on;

%% 7. Save
outFile = fullfile(thisFileDir, 'phase6b_results.mat');
save(outFile, 'scenario_test', 'test_lmpc_days', 'test_baseline_days', ...
     'mean_Gm_lmpc', 'tight_lmpc', 'infeasible_lmpc', ...
     'mean_Gm_base', 'tight_base', 'test_seed');
fprintf('\nPhase 6b results saved to %s\n', outFile);
fprintf('=== PHASE 6b complete ===\n');
