function results = simulate_pzmpc_closed_loop(dmodel, opt, iob, scenario, x0, N, n_steps)
% SIMULATE_PZMPC_CLOSED_LOOP Runs a receding-horizon closed-loop
% simulation of the baseline pZMPC controller over n_steps sampling
% instants, using the pre-built YALMIP optimizer from
% build_pzmpc_optimizer.m.
%
% INPUT:
%   dmodel   - discrete pulsatile model struct
%   opt      - YALMIP optimizer object (see build_pzmpc_optimizer.m)
%   iob      - IOB design constants struct (see compute_iob_constants.m)
%   scenario - disturbance scenario struct (see build_scenario.m)
%   x0       - initial state (7x1)
%   N        - MPC horizon length (must match the one used to build opt)
%   n_steps  - number of closed-loop steps to simulate
%
% OUTPUT:
%   results - struct with fields:
%     x            (7 x n_steps+1) closed-loop state trajectory
%     u            (1 x n_steps)   applied insulin input [U/min]
%     t            (1 x n_steps+1) time vector [min]
%     n_infeasible (scalar) number of steps where the QP was infeasible
%                  (a nonzero value signals a modelling/tuning issue to
%                  investigate before moving to later phases)

Ad  = dmodel.Ad;
Bdu = dmodel.Bdu;
Bdr = dmodel.Bdr;
Bdp = dmodel.Bdp;
Ed  = dmodel.Ed;
Ts  = dmodel.Ts;
n = size(Ad,1);

x_traj = zeros(n, n_steps+1);
u_traj = zeros(1, n_steps);
x_traj(:,1) = x0;

r_full = scenario.r;
p_full = scenario.p;
N_scenario = length(r_full);

n_infeasible = 0;

for k = 1:n_steps
    % --- Build predicted disturbance horizon (zero-padded at the end) ---
    idx = k : (k+N-1);
    valid = idx <= N_scenario;
    r_h = zeros(1,N);
    p_h = zeros(1,N);
    r_h(valid) = r_full(idx(valid));
    p_h(valid) = p_full(idx(valid));

    % --- Build IOB bound over the horizon ---
    % Horizon step j (1..N) corresponds to absolute time (k+j-1)*Ts
    t_abs_horizon = (k : (k+N-1)) * Ts;
    iob_h = get_iob_bound_at_time(iob, t_abs_horizon);

    % --- Solve the pZMPC QP ---
    [u_sol, errorcode] = opt(x_traj(:,k), r_h, p_h, iob_h);
    if errorcode ~= 0
        n_infeasible = n_infeasible + 1;
        warning('simulate_pzmpc_closed_loop:infeasible', ...
            'Step %d (t=%.0f min): solver returned error code %d', ...
            k, (k-1)*Ts, errorcode);
        u_apply = 0;   % fail-safe: suspend insulin if the QP fails
    else
        u_apply = u_sol(1);
    end
    u_traj(k) = u_apply;

    % --- Propagate TRUE dynamics with the actual current disturbance ---
    r_now = 0; p_now = 0;
    if k <= N_scenario
        r_now = r_full(k);
        p_now = p_full(k);
    end
    x_traj(:,k+1) = Ad*x_traj(:,k) + Bdu*u_apply + Bdr*r_now + Bdp*p_now + Ed;
end

results.x = x_traj;
results.u = u_traj;
results.t = (0:n_steps) * Ts;
results.n_infeasible = n_infeasible;
end
