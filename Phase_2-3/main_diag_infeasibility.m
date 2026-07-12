%% MAIN_DIAG_INFEASIBILITY
%
% ONE-OFF DIAGNOSTIC SCRIPT (not part of the regular pipeline). Runs Day 1
% of the training scenario using the SOFTENED pZMPC optimizer
% (build_pzmpc_optimizer_diag.m), which can never be infeasible, and
% records the exact slack values at every step. Wherever the ORIGINAL
% (hard-constrained) optimizer reported "solver returned error code 1",
% this script shows exactly WHICH constraint (glycemia upper bound, IOB
% bound, or terminal equilibrium) needed to be relaxed, and by how much.
%
% Run this from the Phase_2-3/ folder (needs the same files as
% main_phase2.m, plus build_pzmpc_optimizer_diag.m and
% compute_equilibrium_map.m).

clear; clc; close all;

thisFileDir = fileparts(mfilename('fullpath'));
load(fullfile(thisFileDir, 'phase1_results.mat'), ...
     'theta', 'dmodel', 'eq', 'iob', 'scenario', 'Ts');

fprintf('=== DIAGNOSTIC: locating the true infeasible constraint (Day 1) ===\n\n');
fprintf('Day 1 CHO amounts: breakfast=%.1fg, lunch=%.1fg, dinner=%.1fg\n', ...
    scenario.cho_amounts(1,:));
fprintf('Day 1 workout: %d\n\n', scenario.workout_days(1));

N = 72; Umax = 15; Gmin = 54; Gmax = 300; Ymin = 70; Ymax = 140;
Q = 1; R = 100; rho_hyper = 1e6; rho_hypo = 1e9;
penalty = 1e6;   % equal diagnostic penalty for every slack type

[opt, ~] = build_pzmpc_optimizer_diag(dmodel, theta.theta4, N, Umax, ...
    Gmin, Gmax, Ymin, Ymax, Q, R, rho_hyper, rho_hypo, penalty);

Ti = scenario.samples_per_iteration;
x0 = eq.xs;
r_full = scenario.r(1:Ti);
p_full = scenario.p(1:Ti);

x_traj = zeros(7, Ti+1); x_traj(:,1) = x0;
dG_lo_trace = zeros(1,Ti); dG_hi_trace = zeros(1,Ti);
dIOB_trace  = zeros(1,Ti); dT_trace = zeros(3,Ti);

Ad=dmodel.Ad; Bdu=dmodel.Bdu; Bdr=dmodel.Bdr; Bdp=dmodel.Bdp; Ed=dmodel.Ed;

for k = 1:Ti
    idx = k:(k+N-1);
    valid = idx <= Ti;
    r_h = zeros(1,N); p_h = zeros(1,N);
    r_h(valid) = r_full(idx(valid));
    p_h(valid) = p_full(idx(valid));
    t_abs_horizon = (k:(k+N-1)) * Ts;
    iob_h = get_iob_bound_at_time(iob, t_abs_horizon);

    sol = opt(x_traj(:,k), r_h, p_h, iob_h);
    u_sol = sol{1}; dG_lo_sol = sol{2}; dG_hi_sol = sol{3};
    dIOB_sol = sol{4}; dT_sol = sol{5};

    % Record the MAXIMUM slack requested anywhere in THIS step's horizon
    % (a large value means the corresponding hard constraint would have
    % been infeasible somewhere within the next 6 hours from this step).
    dG_lo_trace(k) = max(dG_lo_sol);
    dG_hi_trace(k) = max(dG_hi_sol);
    dIOB_trace(k)  = max(dIOB_sol);
    dT_trace(:,k)  = dT_sol;

    u_apply = u_sol(1);
    r_now = r_full(k); p_now = p_full(k);
    x_traj(:,k+1) = Ad*x_traj(:,k) + Bdu*u_apply + Bdr*r_now + Bdp*p_now + Ed;
end

%% Report: where are the slacks significantly nonzero?
threshold = 0.5;   % ignore tiny numerical noise
fprintf('--- Steps where each constraint needed relaxation (> %.1f) ---\n', threshold);
fprintf('Glycemia LOWER bound (Gmin) violated at steps: %s\n', mat2str(find(dG_lo_trace > threshold)));
fprintf('Glycemia UPPER bound (Gmax) violated at steps: %s\n', mat2str(find(dG_hi_trace > threshold)));
fprintf('IOB bound violated at steps: %s\n', mat2str(find(dIOB_trace > threshold)));
fprintf('Terminal equilibrium violated (any component) at steps: %s\n\n', ...
    mat2str(find(any(dT_trace > threshold, 1))));

%% Plot all four slack traces together for visual correlation
figure('Name','Diagnostic: which constraint is actually infeasible');
t = (1:Ti)*Ts/60;

subplot(4,1,1);
plot(t, dG_hi_trace, 'r-'); ylabel('Gmax slack'); grid on;
title('Diagnostic slack traces -- large values pinpoint the true infeasible constraint');

subplot(4,1,2);
plot(t, dIOB_trace, 'm-'); ylabel('IOB slack'); grid on;

subplot(4,1,3);
plot(t, max(dT_trace,[],1), 'b-'); ylabel('Terminal slack'); grid on;

subplot(4,1,4);
plot(t, x_traj(1,1:end-1), 'k-'); ylabel('Glycemia [mg/dL]'); xlabel('Time [h]'); grid on;

fprintf('=== DIAGNOSTIC complete ===\n');
