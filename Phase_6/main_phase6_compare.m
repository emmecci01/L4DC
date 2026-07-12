%% MAIN_PHASE6_COMPARE
%
% Phase 6a of the project: assembles the full-week CONTINUOUS
% trajectories (glycemia + insulin) for both controllers -- the pZMPC
% baseline (Phase 3) and FIT (day1) + LMPC (days 2-7) (Phase 5) -- on
% the SAME real randomized week (seed=42), and plots them overlaid for
% direct visual comparison. 

clear; clc; close all;

thisFileDir = fileparts(mfilename('fullpath'));

load(fullfile(thisFileDir, '..', 'Phase_2-3', 'phase1_results.mat'), 'Ts');
load(fullfile(thisFileDir, 'phase5_results.mat'), 'day_results', 'baseline_days');

fprintf('=== PHASE 6a: full-week comparison ===\n\n');

[X_lmpc, U_lmpc, t_full] = concat_days(day_results, Ts);
[X_base, U_base, ~]      = concat_days(baseline_days, Ts);

Gm_lmpc = X_lmpc(1,:);
Gm_base = X_base(1,:);

%% Full-week performance metrics (for the report, matching Phase 3/5 style)
fprintf('%-25s %12s %12s\n', '', 'pZMPC', 'FIT+LMPC');
fprintf('%-25s %12.2f %12.2f\n', 'Mean glycemia [mg/dL]', mean(Gm_base), mean(Gm_lmpc));
fprintf('%-25s %12.2f %12.2f\n', 'Time in [70,140] [%%]', ...
    100*mean(Gm_base>=70 & Gm_base<=140), 100*mean(Gm_lmpc>=70 & Gm_lmpc<=140));
fprintf('%-25s %12.2f %12.2f\n', 'Time in [70,180] [%%]', ...
    100*mean(Gm_base>=70 & Gm_base<=180), 100*mean(Gm_lmpc>=70 & Gm_lmpc<=180));
fprintf('%-25s %12.2f %12.2f\n', 'Time > 180 [%%]', ...
    100*mean(Gm_base>180), 100*mean(Gm_lmpc>180));
fprintf('%-25s %12.2f %12.2f\n', 'Time < 70 [%%]', ...
    100*mean(Gm_base<70), 100*mean(Gm_lmpc<70));
fprintf('%-25s %12.2f %12.2f\n\n', 'Total insulin [U]', sum(U_base)*1, sum(U_lmpc)*1);
% NOTE: total insulin above uses dTs implicitly = 1 (matches the
% project's dTs=1min); if dTs is ever changed, multiply by dTs instead.

%% Plots
figure('Name','Phase 6a - Full week comparison (pZMPC vs FIT+LMPC)');

subplot(3,1,1);
plot(t_full/60, Gm_base, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.1); hold on;
plot(t_full/60, Gm_lmpc, 'b-', 'LineWidth', 1.2);
yline(70,'g--'); yline(140,'g--');
xlabel('Time [h]'); ylabel('Glycemia [mg/dL]');
legend('pZMPC baseline','FIT (day1) + LMPC (days 2-7)','Location','best');
title('Glycemia over the full week (same real week, seed=42)');
grid on;

subplot(3,1,2);
stairs(t_full(1:end-1)/60, U_lmpc, 'b-', 'LineWidth', 1);
xlabel('Time [h]'); ylabel('Insulin [U/min]');
title('FIT+LMPC insulin infusion (full week)');
grid on;

subplot(3,1,3);
stairs(t_full(1:end-1)/60, U_base, 'r-', 'LineWidth', 1);
xlabel('Time [h]'); ylabel('Insulin [U/min]');
title('pZMPC baseline insulin infusion (full week)');
grid on;

fprintf('=== PHASE 6a complete ===\n');
