function J = compute_cost_to_go(h)
% COMPUTE_COST_TO_GO Computes the cost-to-go (cumulative future cost)
% associated with every stored state of a single iteration trajectory.

Ti = length(h);
J = zeros(1, Ti+1);
J(Ti+1) = 0;
for k = Ti:-1:1
    J(k) = h(k) + J(k+1);
end
end
