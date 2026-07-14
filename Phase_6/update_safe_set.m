function SS = update_safe_set(SS, X_new, U_new, t_new, xs, us, Q, R, Gmin_accept, Gmax_accept)
% UPDATE_SAFE_SET Appends a newly completed LMPC iteration trajectory to
% an existing sampled safe set struct (see build_sampled_safe_set.m),
% computing its stage cost and cost-to-go and incrementing SS.n_iterations 
% by one -- but ONLY IF the iteration is ACCEPTED (see filter below).

if nargin < 9,  Gmin_accept = 80;  end
if nargin < 10, Gmax_accept = 150; end
 
final_glycemia = X_new(1, end);
 
if final_glycemia < Gmin_accept || final_glycemia > Gmax_accept
    fprintf(['update_safe_set: day REJECTED (final glycemia = %.2f mg/dL, ' ...
        'outside the acceptance band [%.0f,%.0f] mg/dL) -- NOT added to ' ...
        'the safe set.\n'], final_glycemia, Gmin_accept, Gmax_accept);
    return   % SS returned unchanged
end
 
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
 
fprintf(['update_safe_set: day ACCEPTED (final glycemia = %.2f mg/dL, ' ...
    'within [%.0f,%.0f] mg/dL) -- added to the safe set.\n'], ...
    final_glycemia, Gmin_accept, Gmax_accept);
end