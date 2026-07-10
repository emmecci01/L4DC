function pooled = get_pooled_safe_set(SS, j)
% GET_POOLED_SAFE_SET Pools together the stored states/costs of
% iterations 1..j of a sampled safe set (SS^j), adding the target equilibrium 
% point O = {xs} with zero cost. The result is ready to be used as the terminal 
% ingredient (lambda-weighted combination) of the Learning MPC
% optimization problem built in Phase 5.

if j < 1 || j > SS.n_iterations
    error('get_pooled_safe_set:badIndex', ...
        'j must be between 1 and %d (SS.n_iterations).', SS.n_iterations);
end

X_list = cell(1,j);
J_list = cell(1,j);
for i = 1:j
    X_list{i} = SS.iterations{i}.X;
    J_list{i} = SS.iterations{i}.J;
end

pooled.X = [X_list{:}, SS.xs];      % append O as an explicit safe point
pooled.J = [J_list{:}, 0];          % with zero cost-to-go
pooled.M = size(pooled.X, 2);
end
