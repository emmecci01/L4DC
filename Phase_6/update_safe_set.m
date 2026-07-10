function SS = update_safe_set(SS, X_new, U_new, t_new, xs, us, Q, R)
% UPDATE_SAFE_SET Appends a newly completed LMPC iteration trajectory to
% an existing sampled safe set struct (see build_sampled_safe_set.m),
% computing its stage cost and cost-to-go the SAME way as in Phase 4, and
% incrementing SS.n_iterations by one.

Ti = size(U_new, 2);
h_vec = compute_stage_cost(X_new(:,1:Ti), U_new, xs, us, Q, R);
J = compute_cost_to_go(h_vec);

it.X = X_new;
it.U = U_new;
it.t = t_new;
it.h = h_vec;
it.J = J;

SS.n_iterations = SS.n_iterations + 1;
SS.iterations{SS.n_iterations} = it;
SS.terminal_distance(SS.n_iterations) = norm(X_new(1:3,end) - xs(1:3));
end
