%% MAIN_PHASE4
% Phase 4 of the project: Day 1 of the week is controlled by the WEAK,
% non-optimized FIT policy (see generate_fit_trajectory.m), which seeds
% the Learning MPC safe set. Day 2 is then controlled by the LMPC for the
% first time, using that minimal seed.

clear; clc; close all;

thisFileDir = fileparts(mfilename('fullpath'));

% Load Phase 1 results -- saved into Phase_2-3/.
load(fullfile(thisFileDir, '..', 'Phase_2-3', 'phase1_results.mat'), ...
     'theta', 'dmodel', 'eq', 'iob', 'scenario', 'Ts', 'dTs');

Q = 1;
R = 100;

fprintf('=== PHASE 4: Day 1 (FIT seed) and Day 2 (first LMPC iteration) ===\n\n');

xs = eq.xs;
us = eq.us;
Ti = scenario.samples_per_iteration;   % samples per day = 288

%% 1. Day 1: FIT policy, starting from x0 = xs
day1_idx = 1:Ti;
r_day1 = scenario.r(day1_idx);
p_day1 = scenario.p(day1_idx);

fit_traj = generate_fit_trajectory(dmodel, xs, us, iob.CR, r_day1, p_day1, Ti, dTs);

fit_iteration.X = fit_traj.x;
fit_iteration.U = fit_traj.u;
fit_iteration.t = fit_traj.t;

SS_seed = build_sampled_safe_set({fit_iteration}, xs, us, Q, R);
pooled_seed = get_pooled_safe_set(SS_seed, 1);
J_fit_seed = SS_seed.iterations{1}.J(1);

fprintf('Day 1 (FIT) simulated: J(x0) = %.4f\n', J_fit_seed);
fprintf('CHO amounts today: breakfast=%.1fg, lunch=%.1fg, dinner=%.1fg\n', ...
    scenario.cho_amounts(1,:));
fprintf('Workout today: %d\n', scenario.workout_days(1));
fprintf('Seed safe set SS^0: %d points (Day 1 + O)\n\n', pooled_seed.M);

x0_day2 = fit_traj.x(:, end);   % CHAINED: Day 2 starts where Day 1 ended

%% 2. Build the LMPC optimizer (same tuning as the pZMPC, Phase 2-3)
N = 72;
Umax = 15;
Gmin = 54; Gmax = 300;
Ymin = 80; Ymax = 150;
rho_hyper = 1e6;
rho_hypo  = 1e9;

fprintf('Building LMPC optimizer (N=%d, M=%d stored points)...\n', N, pooled_seed.M);
[opt, vars] = build_lmpc_optimizer(dmodel, theta.theta4, N, Umax, ...
    Gmin, Gmax, Ymin, Ymax, Q, R, rho_hyper, rho_hypo, xs, us, ...
    pooled_seed.X, pooled_seed.J); 
fprintf('Optimizer built.\n\n');

%% 3. Day 2: first real LMPC iteration, starting from x0_day2 (chained)
day2_idx = (Ti+1):(2*Ti);
r_day2 = scenario.r(day2_idx);
p_day2 = scenario.p(day2_idx);

fprintf('Running LMPC closed-loop simulation for Day 2 (%d steps)...\n', Ti);
results_lmpc = simulate_lmpc_closed_loop(dmodel, opt, iob, ...
    r_day2, p_day2, x0_day2, N, Ti);
fprintf('Simulation complete. Infeasible steps: %d / %d\n', ...
    results_lmpc.n_infeasible, Ti);
fprintf('CHO amounts today: breakfast=%.1fg, lunch=%.1fg, dinner=%.1fg\n', ...
    scenario.cho_amounts(2,:));
fprintf('Workout today: %d\n\n', scenario.workout_days(2));

%% 4. Compare: Day 1 (FIT) vs Day 2 (LMPC) -- different days, different
%    tasks, so this is a rough "did the controller do reasonably well"
%    check, not a strict same-task comparison.
Gm_lmpc = results_lmpc.x(1,:);
Gm_fit  = fit_iteration.X(1,:);

fprintf('--- Comparison: Day 1 (FIT) vs Day 2 (LMPC) -- different real days ---\n');
fprintf('%-30s %12s %12s\n', '', 'Day 1 (FIT)', 'Day 2 (LMPC)');
fprintf('%-30s %12.2f %12.2f\n', 'Mean glycemia [mg/dL]', mean(Gm_fit), mean(Gm_lmpc));
fprintf('%-30s %12.2f %12.2f\n', 'Time in [80,150] [%%]', ...
    100*mean(Gm_fit>=80 & Gm_fit<=150), 100*mean(Gm_lmpc>=80 & Gm_lmpc<=150));
fprintf('%-30s %12.2f %12.2f\n', 'Time in [80,180] [%%]', ...
    100*mean(Gm_fit>=80 & Gm_fit<=180), 100*mean(Gm_lmpc>=80 & Gm_lmpc<=180));
fprintf('%-30s %12.2f %12.2f\n', 'Total insulin [U]', ...
    sum(fit_iteration.U)*dTs, sum(results_lmpc.u)*dTs);

h_lmpc = compute_stage_cost(results_lmpc.x(:,1:Ti), results_lmpc.u, xs, us, Q, R);
J_lmpc_vec = compute_cost_to_go(h_lmpc);
J_lmpc = J_lmpc_vec(1);

fprintf('\nJ_FIT_seed (Day 1) = %.4f\n', J_fit_seed);
fprintf('J_LMPC     (Day 2) = %.4f\n', J_lmpc);
fprintf('(NOTE: not a strict Theorem 7.2 check -- different day, different x0)\n\n');

%% 5. Plots
figure('Name','Phase 4 - Day 1 (FIT) vs Day 2 (LMPC)');

subplot(2,1,1);
plot(fit_iteration.t/60, Gm_fit, 'Color', [0.85 0.33 0.10], 'LineWidth', 1.2); hold on;
plot(results_lmpc.t/60, Gm_lmpc, 'b-', 'LineWidth', 1.2);
yline(80,'g--'); yline(150,'g--');
xlabel('Time within day [h]'); ylabel('Glycemia [mg/dL]');
legend('Day 1: FIT (weak seed)','Day 2: LMPC (first iteration)','Location','best');
title('Glycemia: Day 1 (FIT) vs Day 2 (LMPC) -- different real days');
grid on;

subplot(2,1,2);
plot(fit_iteration.t/60, SS_seed.iterations{1}.J, 'Color', [0.85 0.33 0.10], 'LineWidth', 1.2); hold on;
plot(results_lmpc.t/60, J_lmpc_vec, 'b-', 'LineWidth', 1.2);
xlabel('Time within day [h]'); ylabel('Cost-to-go J');
legend('Day 1: FIT','Day 2: LMPC','Location','best');
title('Value function: Day 1 (FIT) vs Day 2 (LMPC)');
grid on;

%% 6. Grow the safe set with Day 2's LMPC iteration
SS_1 = update_safe_set(SS_seed, results_lmpc.x, results_lmpc.u, results_lmpc.t, ...
    xs, us, Q, R);
fprintf('Safe set grown: SS^1 now has %d iterations (%d points total)\n', ...
    SS_1.n_iterations, SS_1.n_iterations*(Ti+1) + 1);

x0_day3 = results_lmpc.x(:, end);   % CHAINED: Day 3 (Phase 6) starts here

%% 7. Save results for Phase 6
outDir = fullfile(thisFileDir, '..', 'Phase_5');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
outFile = fullfile(outDir, 'phase4_results.mat');
save(outFile, 'SS_1', 'results_lmpc', 'fit_iteration', 'J_fit_seed', 'J_lmpc', ...
     'x0_day3', 'N', 'Umax', 'Gmin', 'Gmax', 'Ymin', 'Ymax', 'Q', 'R', ...
     'rho_hyper', 'rho_hypo');
fprintf('Phase 4 results saved to %s\n', outFile);
fprintf('=== PHASE 4 complete ===\n');
