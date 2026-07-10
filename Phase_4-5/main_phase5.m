%% MAIN_PHASE5
%
% Phase 5 of the project: builds the Learning MPC (LMPC) -- the pZMPC of
% Phase 2-3 with its terminal constraint/cost replaced by the learned
% ingredient (lambda-weighted sampled safe set + value function) built in
% Phase 4 -- and tests it on ONE iteration (2 days), using the safe set
% SS^0 seeded ONLY by iteration 1 of the baseline trajectory.

clear; clc; close all;

thisFileDir = fileparts(mfilename('fullpath'));

% Load Phase 1 results -- saved into Phase_2-3/ by main_phase1.m.
load(fullfile(thisFileDir, '..', 'Phase_2-3', 'phase1_results.mat'), ...
     'theta', 'dmodel', 'eq', 'iob', 'scenario', 'Ts', 'dTs');

% Load Phase 4 results (the sampled safe set SS built from the 14-day
% baseline) -- saved into this script's own folder (Phase_5/) by
% main_phase4.m.
load(fullfile(thisFileDir, 'phase4_results.mat'), 'SS', 'Q', 'R');

fprintf('=== PHASE 5: Learning MPC, first test iteration ===\n\n');

xs = eq.xs;
us = eq.us;

%% 1. Build the minimal seed safe set (baseline iteration 1 only)
SS_seed.iterations = SS.iterations(1);
SS_seed.terminal_distance = SS.terminal_distance(1);
SS_seed.xs = SS.xs;
SS_seed.us = SS.us;
SS_seed.n_iterations = 1;

pooled_seed = get_pooled_safe_set(SS_seed, 1);
fprintf('Seed safe set SS^0: %d points (iteration 1 of the baseline + O)\n\n', ...
    pooled_seed.M);

%% 2. Build the LMPC optimizer (same tuning as the pZMPC, Phase 2-3)
N = 72;
Umax = 15;
Gmin = 54; Gmax = 300;
Ymin = 70; Ymax = 140;
rho_hyper = 1e6;
rho_hypo  = 1e9;

fprintf('Building LMPC optimizer (N=%d, M=%d stored points)...\n', N, pooled_seed.M);
[opt, vars] = build_lmpc_optimizer(dmodel, theta.theta4, N, Umax, ...
    Gmin, Gmax, Ymin, Ymax, Q, R, rho_hyper, rho_hypo, xs, us, ...
    pooled_seed.X, pooled_seed.J); %#ok<ASGLU>
fprintf('Optimizer built.\n\n');

%% 3. Simulate ONE new iteration with the LMPC, starting from x0 = xs
Ti = scenario.samples_per_iteration;   % 576 steps = 2 days
r_local = scenario.r(1:Ti);            % iteration 1's own meal pattern,
p_local = scenario.p(1:Ti);            % reused since 2-day periodic

fprintf('Running LMPC closed-loop simulation over %d steps (%.1f days)...\n', ...
    Ti, Ti*Ts/1440);
results_lmpc = simulate_lmpc_closed_loop(dmodel, opt, iob, ...
    r_local, p_local, xs, N, Ti);
fprintf('Simulation complete. Infeasible steps: %d / %d\n\n', ...
    results_lmpc.n_infeasible, Ti);

%% 4. Compare directly against baseline iteration 1
baseline_it1 = SS.iterations{1};

Gm_lmpc = results_lmpc.x(1,:);
Gm_base = baseline_it1.X(1,:);

fprintf('--- Comparison: baseline iteration 1 vs. LMPC iteration (same x0=xs) ---\n');
fprintf('%-30s %12s %12s\n', '', 'Baseline', 'LMPC');
fprintf('%-30s %12.2f %12.2f\n', 'Mean glycemia [mg/dL]', ...
    mean(Gm_base), mean(Gm_lmpc));
fprintf('%-30s %12.2f %12.2f\n', 'Time in [70,140] [%%]', ...
    100*mean(Gm_base>=70 & Gm_base<=140), 100*mean(Gm_lmpc>=70 & Gm_lmpc<=140));
fprintf('%-30s %12.2f %12.2f\n', 'Time in [70,180] [%%]', ...
    100*mean(Gm_base>=70 & Gm_base<=180), 100*mean(Gm_lmpc>=70 & Gm_lmpc<=180));
fprintf('%-30s %12.2f %12.2f\n', 'Total insulin [U]', ...
    sum(baseline_it1.U)*dTs, sum(results_lmpc.u)*dTs);

% --- THE key comparison for Theorem 7.2: iteration cost J(x0) ---
J_baseline = baseline_it1.J(1);   % cost-to-go at t=0 of baseline iteration 1
h_lmpc = compute_stage_cost(results_lmpc.x(:,1:Ti), results_lmpc.u, xs, us, Q, R);
J_lmpc_vec = compute_cost_to_go(h_lmpc);
J_lmpc = J_lmpc_vec(1);           % cost-to-go at t=0 of the new LMPC iteration

fprintf('\n--- Iteration cost J(x0) (Theorem 7.2 check) ---\n');
fprintf('J_baseline (iteration 1) = %.4f\n', J_baseline);
fprintf('J_LMPC     (this test)   = %.4f\n', J_lmpc);
if J_lmpc <= J_baseline
    fprintf('=> J_LMPC <= J_baseline: consistent with Theorem 7.2 (non-increasing cost).\n\n');
else
    fprintf(['=> WARNING: J_LMPC > J_baseline. This does not match the expected\n' ...
        '   Theorem 7.2 behaviour and should be investigated (tuning, safe set\n' ...
        '   size, or a modelling inconsistency) before proceeding.\n\n']);
end

%% 5. Plots
figure('Name','Phase 5 - LMPC vs baseline (same initial condition)');

subplot(2,1,1);
plot(baseline_it1.t/60, Gm_base, 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2); hold on;
plot(results_lmpc.t/60, Gm_lmpc, 'b-', 'LineWidth', 1.2);
yline(70,'g--'); yline(140,'g--');
xlabel('Time [h]'); ylabel('Glycemia [mg/dL]');
legend('Baseline pZMPC (iteration 1)','LMPC (this test)','Location','best');
title('Glycemia: baseline vs. LMPC, same x_0 = x_s');
grid on;

subplot(2,1,2);
plot(baseline_it1.t/60, baseline_it1.J, 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2); hold on;
plot(results_lmpc.t/60, J_lmpc_vec, 'b-', 'LineWidth', 1.2);
xlabel('Time [h]'); ylabel('Cost-to-go J');
legend('Baseline pZMPC','LMPC','Location','best');
title('Value function: baseline vs. LMPC');
grid on;

%% 6. Grow the safe set with this new LMPC iteration
SS_1 = update_safe_set(SS_seed, results_lmpc.x, results_lmpc.u, results_lmpc.t, ...
    xs, us, Q, R);
fprintf('Safe set grown: SS^1 now has %d iterations (%d points total)\n', ...
    SS_1.n_iterations, SS_1.n_iterations*(Ti+1) + 1);

%% 7. Save results for Phase 6
% Output saved into Phase_6/, the next phase's folder (created if
% missing). Rename this target folder if Phase 6 ends up merged with
% Phase 5 in your directory layout.
outDir = fullfile(thisFileDir, '..', 'Phase_6');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
outFile = fullfile(outDir, 'phase5_results.mat');
save(outFile, 'SS_1', 'results_lmpc', 'J_baseline', 'J_lmpc', ...
     'N', 'Umax', 'Gmin', 'Gmax', 'Ymin', 'Ymax', 'Q', 'R', ...
     'rho_hyper', 'rho_hypo');
fprintf('Phase 5 results saved to %s\n', outFile);
fprintf('=== PHASE 5 complete ===\n');
