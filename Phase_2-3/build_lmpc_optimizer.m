function [opt, vars] = build_lmpc_optimizer(dmodel, theta4, N, Umax, Gmin, Gmax, Ymin, Ymax, Q, R, rho_hyper, rho_hypo, xs, us, Xpooled, Jpooled)
% BUILD_LMPC_OPTIMIZER Builds the YALMIP optimizer object implementing
% the Learning MPC (LMPC) of the course L-MPC notes, Chapter 7
% (eq. 7.4-7.6), adapted to the pulsatile Artificial Pancreas model of
% Phases 1-3.
%
% DIFFERENCES FROM THE BASELINE pZMPC (build_pzmpc_optimizer.m):
%   1. The floating artificial equilibrium (ua, ya) is REMOVED entirely.
%      The dynamic stage cost now tracks the FIXED rest equilibrium
%      O = (us, xs) computed in Phase 1 -- the SAME h(x,u) used to build
%      the safe set / value function in Phase 4 (consistency here is
%      essential, per Assumption 6.1 of the course notes).
%   2. The terminal equality constraint C~x(N)=xa is REPLACED by the
%      LEARNED terminal ingredient: the terminal state (controllable
%      components x1,x2,x3) must be a convex combination (lambda >= 0,
%      sum(lambda)=1) of the states stored in the pooled sampled safe
%      set, and the terminal cost is the SAME convex combination of their
%      associated cost-to-go values J (see get_pooled_safe_set.m,
%      Phase 4). This is exactly eq. (7.4)-(7.6) of the course notes.
%   3. The soft target-zone slack constraint is kept (same safety-margin
%      role as in the pZMPC), but now guards the terminal GLYCEMIA value
%      directly (x1 at the end of the horizon), since there is no longer
%      an artificial ya to guard instead.
%
% The pooled safe set (Xpooled, Jpooled) is FIXED DATA baked into the
% optimizer at build time (NOT an online parameter): whenever the safe
% set grows (once per completed LMPC iteration, see update_safe_set.m),
% this function must be called again to rebuild the optimizer. This is
% computationally cheap (symbolic QP setup only, no solving) and happens
% once per 2-day iteration, not once per 5-minute time step.
%
% ONLINE PARAMETERS (provided at each call of the returned optimizer):
%   x0, r_h, p_h, iob_h -- same meaning as in build_pzmpc_optimizer.m
%
% INPUT:
%   dmodel, theta4, N, Umax, Gmin, Gmax, Ymin, Ymax, Q, R, rho_hyper,
%   rho_hypo -- same as build_pzmpc_optimizer.m
%   xs, us    - fixed target equilibrium (Phase 1)
%   Xpooled   - (7 x M) pooled sampled safe set states (Phase 4,
%               get_pooled_safe_set.m)
%   Jpooled   - (1 x M) pooled cost-to-go values, matching Xpooled columns
%
% OUTPUT:
%   opt  - YALMIP optimizer object. Call as:
%            [u_sol, errorcode] = opt(x0, r_h, p_h, iob_h);
%          u_sol is the optimal input sequence (1xN); in receding-horizon
%          operation only u_sol(1) is applied to the plant.
%   vars - struct with YALMIP variable handles (u, lambda, d_hyper,
%          d_hypo, x), kept for inspection/debugging.

Ad  = dmodel.Ad;
Bdu = dmodel.Bdu;
Bdr = dmodel.Bdr;
Bdp = dmodel.Bdp;
Ed  = dmodel.Ed;
n = size(Ad,1);
M = size(Xpooled,2);

% --- Decision variables ---
u       = sdpvar(1,N);
lambda  = sdpvar(M,1);
d_hyper = sdpvar(1,1);
d_hypo  = sdpvar(1,1);

% --- Online parameters ---
x0    = sdpvar(n,1);
r_h   = sdpvar(1,N);
p_h   = sdpvar(1,N);
iob_h = sdpvar(1,N);

% --- State prediction (x(:,k) corresponds to paper's x(k-1), so that
%     x(:,1) = x(0) = x0, ..., x(:,N+1) = x(N) ) ---
x = sdpvar(n, N+1);
constraints = [x(:,1) == x0];
for k = 1:N
    constraints = [constraints, ...
        x(:,k+1) == Ad*x(:,k) + Bdu*u(k) + Bdr*r_h(k) + Bdp*p_h(k) + Ed]; %#ok<AGROW>
end

% --- Input constraints ---
constraints = [constraints, 0 <= u <= Umax];

% --- State constraints: glycemia bounds + IOB bound, k=1..N ---
for k = 1:N
    constraints = [constraints, ...
        Gmin <= x(1,k+1) <= Gmax, ...
        theta4*(x(2,k+1) + x(3,k+1)) <= iob_h(k)]; %#ok<AGROW>
end

% --- Learned terminal constraint (lambda-weighted safe set, eq. 7.5e) ---
constraints = [constraints, ...
    x(1:3, N+1) == Xpooled(1:3,:) * lambda, ...
    sum(lambda) == 1, ...
    lambda >= 0];

% --- Soft target-zone constraint on terminal glycemia ---
constraints = [constraints, ...
    Ymin - d_hypo <= x(1,N+1), x(1,N+1) <= Ymax + d_hyper, ...
    d_hypo >= 0, d_hyper >= 0];

% --- Cost function (eq. 7.4 of the course notes, adapted) ---
Vdyn = 0;
for k = 1:N
    Vdyn = Vdyn + Q*(x(1,k) - xs(1))^2 + R*(u(k) - us)^2;
end
Vterm = Jpooled * lambda;                       % learned terminal cost
Vs = rho_hyper*d_hyper^2 + rho_hypo*d_hypo^2;    % safety slack cost
objective = Vdyn + Vterm + Vs;

% --- Build the optimizer object (QP, solved with quadprog) ---
%
% SOLVER ROBUSTNESS NOTE: see build_pzmpc_optimizer.m for the full
% explanation. 'active-set' was attempted and reverted (incompatible
% with YALMIP's parametric optimizer object here); the residual
% infeasibility rate is accepted as a documented limitation given the
% project deadline.
options = sdpsettings('solver','quadprog','verbose',0, ...
    'quadprog.MaxIter', 2000, ...
    'quadprog.TolCon', 1e-6, ...
    'quadprog.TolFun', 1e-8);
opt = optimizer(constraints, objective, options, {x0, r_h, p_h, iob_h}, u);

vars.u = u;
vars.lambda = lambda;
vars.d_hyper = d_hyper;
vars.d_hypo = d_hypo;
vars.x = x;
end
