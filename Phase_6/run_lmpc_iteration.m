function [SS, J0, results] = run_lmpc_iteration(dmodel, theta4, N, Umax, Gmin, Gmax, Ymin, Ymax, Q, R, rho_hyper, rho_hypo, xs, us, SS, iob, r_local, p_local, x0, Ti)
% RUN_LMPC_ITERATION Runs a single Learning MPC iteration (one day) using
% the CURRENT safe set SS (pooling ALL iterations stored in it so far),
% simulates the day's own randomized meal/PA disturbance starting from an
% EXPLICIT initial state x0, computes the iteration's cost-to-go J(x0),
% and returns the safe set grown with this new iteration appended.

pooled = get_pooled_safe_set(SS, SS.n_iterations);

[opt, ~] = build_lmpc_optimizer(dmodel, theta4, N, Umax, Gmin, Gmax, ...
    Ymin, Ymax, Q, R, rho_hyper, rho_hypo, xs, us, pooled.X, pooled.J);

results = simulate_lmpc_closed_loop(dmodel, opt, iob, r_local, p_local, x0, N, Ti);

h = compute_stage_cost(results.x(:,1:Ti), results.u, xs, us, Q, R);
Jvec = compute_cost_to_go(h);
J0 = Jvec(1);

SS = update_safe_set(SS, results.x, results.u, results.t, xs, us, Q, R);
end
