function h = compute_stage_cost(X, U, xs, us, Q, R)
% COMPUTE_STAGE_COST Computes the Learning MPC stage cost h(x,u), used to
% build the cost-to-go / value function of the sampled safe set, evaluated 
% relative to the FIXED rest equilibrium O = (us, xs) computed in Phase 1 
% -- NOT the floating artificial equilibrium (ua, ya) used internally by
% the baseline pZMPC of Phase 2-3 (article).

h = Q*(X(1,:) - xs(1)).^2 + R*(U - us).^2;
end

