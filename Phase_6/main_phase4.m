%% MAIN_PHASE4
%
% Phase 4: builds the sampled safe set (SS^j) and the associated
% cost-to-go / value function from the 14-day closed-loop baseline pZMPC 
% trajectory generated in Phase 3. This safe set (used implicitly via 
% lambda-weights) becomes the terminal ingredient of the Learning MPC built 
% in Phase 5.

clear; clc; close all;
 
thisFileDir = fileparts(mfilename('fullpath'));
 
% Load Phase 1 results (for xs, us, scenario, Ts) -- Phase 1 saved its
% output into Phase_2-3/, reached here via a relative path.
load(fullfile(thisFileDir, '..', 'Phase_2-3', 'phase1_results.mat'), ...
     'eq', 'scenario', 'Ts');
 
% Load Phase 3 results (the 14-day baseline closed-loop trajectory) --
% Phase 2-3 saved its output into Phase_4/, i.e. this script's own folder.
load(fullfile(thisFileDir, 'phase3_results.mat'), 'results');
 
fprintf('=== PHASE 4: sampled safe set and value function ===\n\n');
 
xs = eq.xs;
us = eq.us;
Q = 1; R = 100;   % same weights as the pZMPC dynamic cost (Phase 2-3),
                  % now evaluated relative to the FIXED equilibrium O
 
%% 1. Split the 14-day trajectory into 7 iterations (2-day blocks)
iterations = split_into_iterations(results, scenario);
fprintf('Split into %d iterations of %d steps each (%.1f days each)\n\n', ...
    numel(iterations), scenario.samples_per_iteration, ...
    scenario.samples_per_iteration*Ts/1440);
 
%% 2. Numerical check: how close is each iteration's start/end to xs?
fprintf('--- Distance to target equilibrium xs (states 1-3, Euclidean) ---\n');
for i = 1:numel(iterations)
    d_start = norm(iterations{i}.X(1:3,1)   - xs(1:3));
    d_end   = norm(iterations{i}.X(1:3,end) - xs(1:3));
    fprintf('Iteration %d: start = %.4f, end = %.4f\n', i, d_start, d_end);
end
fprintf(['NOTE: nonzero values are expected (the baseline pZMPC does not\n' ...
    'force an exact return to equilibrium every 2 days); this is the\n' ...
    'approximation discussed in the report (Ji=0 assumed at each\n' ...
    'iteration boundary). Large/growing values across iterations would\n' ...
    'signal a problem worth investigating before Phase 5.\n\n']);
 
%% 3. Build the sampled safe set (stage cost + cost-to-go per iteration)
SS = build_sampled_safe_set(iterations, xs, us, Q, R);
fprintf('Sampled safe set built: %d iterations, %d points/iteration\n\n', ...
    SS.n_iterations, scenario.samples_per_iteration+1);
 
%% 4. Pool the full safe set (all 7 iterations + O) --
pooled = get_pooled_safe_set(SS, SS.n_iterations);
fprintf('Pooled safe set (all iterations, for reference/Phase 6): %d points\n', ...
    pooled.M);
fprintf('Actual Phase 5 seed will use only iteration 1: %d points\n\n', ...
    scenario.samples_per_iteration + 1);
 
%% 5. Plots
figure('Name','Phase 4 - Sampled safe set and value function');
 
subplot(3,1,1);
plot(iterations{1}.t(1:end-1)/60, SS.iterations{1}.h, 'LineWidth', 1.2);
xlabel('Local time within iteration [h]'); ylabel('Stage cost h');
title('Instantaneous stage cost along iteration 1 (rises/falls with glycemia excursions)');
grid on;
 
subplot(3,1,2);
plot(iterations{1}.t/60, SS.iterations{1}.J, 'LineWidth', 1.2);
xlabel('Local time within iteration [h]'); ylabel('Cost-to-go J');
title('Value function along iteration 1 (monotonically non-increasing by construction)');
grid on;
 
subplot(3,1,3);
scatter(pooled.X(1,:), pooled.J, 8, 'filled');
xlabel('Glycemia x_1 [mg/dL]'); ylabel('Cost-to-go J');
title('Pooled value function vs. glycemia (all 7 iterations + O)');
grid on;
 
%% 6. Save results for Phase 5
outDir = fullfile(thisFileDir);
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
outFile = fullfile(outDir, 'phase4_results.mat');
save(outFile, 'SS', 'pooled', 'xs', 'us', 'Q', 'R');
fprintf('Phase 4 results saved to %s\n', outFile);
fprintf('=== PHASE 4 complete ===\n');
