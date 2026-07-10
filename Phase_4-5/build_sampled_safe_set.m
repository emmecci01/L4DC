function SS = build_sampled_safe_set(iterations, xs, us, Q, R)
% BUILD_SAMPLED_SAFE_SET Builds the sampled safe set data structure from a 
% set of closed-loop iteration trajectories: for each iteration, computes 
% the stage cost and the cost-to-go (value function samples) associated 
% with every stored state.

n_it = length(iterations);
SS.iterations = cell(1, n_it);
SS.terminal_distance = zeros(1, n_it);
 
for i = 1:n_it
    it = iterations{i};
    Ti = size(it.U, 2);
 
    h_vec = compute_stage_cost(it.X(:,1:Ti), it.U, xs, us, Q, R);
    J = compute_cost_to_go(h_vec);
 
    it.h = h_vec;
    it.J = J;
    SS.iterations{i} = it;
 
    SS.terminal_distance(i) = norm(it.X(1:3,end) - xs(1:3));
end
 
SS.xs = xs;
SS.us = us;
SS.n_iterations = n_it;
end
