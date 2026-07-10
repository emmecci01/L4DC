function results = simulate_lmpc_closed_loop(dmodel, opt, iob, r_local, p_local, x0, N, Ti)
% SIMULATE_LMPC_CLOSED_LOOP Runs a receding-horizon closed-loop
% simulation of the Learning MPC controller over ONE iteration (Ti
% steps), using the pre-built YALMIP optimizer from build_lmpc_optimizer.m.

Ad  = dmodel.Ad;
Bdu = dmodel.Bdu;
Bdr = dmodel.Bdr;
Bdp = dmodel.Bdp;
Ed  = dmodel.Ed;
Ts  = dmodel.Ts;
n = size(Ad,1);

x_traj = zeros(n, Ti+1);
u_traj = zeros(1, Ti);
x_traj(:,1) = x0;

n_infeasible = 0;

for k = 1:Ti
    % --- Build predicted disturbance horizon (zero-padded past Ti) ---
    idx = k : (k+N-1);
    valid = idx <= Ti;
    r_h = zeros(1,N);
    p_h = zeros(1,N);
    r_h(valid) = r_local(idx(valid));
    p_h(valid) = p_local(idx(valid));

    % --- Build IOB bound over the horizon (local time = absolute time,
    %     since every LMPC iteration is treated as starting at midnight
    %     of a fresh "day 0", matching how the meal/PA schedule was
    %     originally built in build_scenario.m) ---
    t_abs_horizon = (k : (k+N-1)) * Ts;
    iob_h = get_iob_bound_at_time(iob, t_abs_horizon);

    % --- Solve the LMPC QP ---
    [u_sol, errorcode] = opt(x_traj(:,k), r_h, p_h, iob_h);
    if errorcode ~= 0
        n_infeasible = n_infeasible + 1;
        warning('simulate_lmpc_closed_loop:infeasible', ...
            'Step %d (t=%.0f min): solver returned error code %d', ...
            k, (k-1)*Ts, errorcode);
        u_apply = 0;   % fail-safe: suspend insulin if the QP fails
    else
        u_apply = u_sol(1);
    end
    u_traj(k) = u_apply;

    % --- Propagate TRUE dynamics with the actual current disturbance ---
    r_now = 0; p_now = 0;
    if k <= Ti
        r_now = r_local(k);
        p_now = p_local(k);
    end
    x_traj(:,k+1) = Ad*x_traj(:,k) + Bdu*u_apply + Bdr*r_now + Bdp*p_now + Ed;
end

results.x = x_traj;
results.u = u_traj;
results.t = (0:Ti) * Ts;
results.n_infeasible = n_infeasible;
end
