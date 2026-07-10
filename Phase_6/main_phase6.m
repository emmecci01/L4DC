%% MAIN_PHASE6
%
% Phase 6 of the project: completes the Learning MPC iterative loop.
% Phase 5 ran a single LMPC test iteration (iteration 2, seeded only by
% baseline iteration 1). This script runs the REMAINING iterations
% (3, 4, ..., up to n_target, matching the baseline's 7 iterations for a
% fair final comparison), growing the safe set after each one via
% run_lmpc_iteration.m.

clear; clc; close all;

thisFileDir = fileparts(mfilename('fullpath'));

% Load Phase 1 results -- saved into Phase_2-3/.
load(fullfile(thisFileDir, '..', 'Phase_2-3', 'phase1_results.mat'), ...
     'theta', 'dmodel', 'eq', 'iob', 'scenario', 'Ts');

% Load Phase 4 results (baseline safe set SS, for the flat reference
% cost) -- saved into Phase_4-5/.
load(fullfile(thisFileDir, '..', 'Phase_4-5', 'phase4_results.mat'), 'SS');

% Load Phase 5 results (SS_1: safe set after iteration 2, plus tuning) --
% saved into this script's own folder (Phase_6/).
load(fullfile(thisFileDir, 'phase5_results.mat'), 'SS_1', 'N', 'Umax', ...
     'Gmin', 'Gmax', 'Ymin', 'Ymax', 'Q', 'R', 'rho_hyper', 'rho_hypo');

fprintf('=== PHASE 6: Learning MPC iterative loop ===\n\n');

xs = eq.xs;
us = eq.us;
Ti = scenario.samples_per_iteration;
r_local = scenario.r(1:Ti);
p_local = scenario.p(1:Ti);

n_target = 7;   % match the baseline's 7 iterations for a fair comparison

%% 1. Run the remaining LMPC iterations (from SS_1.n_iterations+1 to n_target)
SS_current = SS_1;
J_lmpc_new = zeros(1, n_target - SS_1.n_iterations);

for k = 1:length(J_lmpc_new)
    j = SS_current.n_iterations + 1;
    tic;
    [SS_current, J0, results_j] = run_lmpc_iteration(dmodel, theta.theta4, ...
        N, Umax, Gmin, Gmax, Ymin, Ymax, Q, R, rho_hyper, rho_hypo, ...
        xs, us, SS_current, iob, r_local, p_local, Ti); %#ok<ASGLU>
    elapsed = toc;
    J_lmpc_new(k) = J0;
    fprintf('Iteration %d done in %.1f s: J = %.4f, infeasible steps = %d, safe set size = %d\n', ...
        j, elapsed, J0, results_j.n_infeasible, SS_current.n_iterations*(Ti+1)+1);
end

%% 2. Assemble full per-iteration cost trajectories (j = 1,...,n_target)
J_baseline_per_iter = zeros(1, n_target);
for i = 1:n_target
    J_baseline_per_iter(i) = SS.iterations{i}.J(1);
end

load(fullfile(thisFileDir, 'phase5_results.mat'), 'J_baseline', 'J_lmpc');
J_lmpc_per_iter = [J_baseline, J_lmpc, J_lmpc_new];   % iteration 1 = baseline
                                                        % (the seed), then
                                                        % Phase 5's iteration,
                                                        % then this loop's

fprintf('\n--- Iteration cost summary ---\n');
fprintf('%-12s %15s %15s\n', 'Iteration', 'J baseline', 'J LMPC');
for i = 1:n_target
    fprintf('%-12d %15.2f %15.2f\n', i, J_baseline_per_iter(i), J_lmpc_per_iter(i));
end

is_nonincreasing = all(diff(J_lmpc_per_iter) <= 1e-6);
fprintf('\nLMPC cost non-increasing across all iterations: %d (1 = true, Theorem 7.2 holds)\n\n', ...
    is_nonincreasing);

%% 3. Plot
figure('Name','Phase 6 - Iteration cost trend (Theorem 7.2)');
plot(1:n_target, J_baseline_per_iter, 'o--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2); hold on;
plot(1:n_target, J_lmpc_per_iter, 'bo-', 'LineWidth', 1.5);
xlabel('Iteration j'); ylabel('Iteration cost J^j_0');
legend('Baseline pZMPC (flat, memoryless)','Learning MPC','Location','best');
title('Iteration cost vs. iteration index: the Theorem 7.2 signature');
grid on;

%% 4. Save results
outDir = fullfile(thisFileDir);
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
outFile = fullfile(outDir, 'phase6_results.mat');
save(outFile, 'SS_current', 'J_baseline_per_iter', 'J_lmpc_per_iter', 'n_target');
fprintf('Phase 6 results saved to %s\n', outFile);
fprintf('=== PHASE 6 complete ===\n');
