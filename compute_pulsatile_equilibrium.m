function eq = compute_pulsatile_equilibrium(dmodel, x1_target)
% COMPUTE_PULSATILE_EQUILIBRIUM Solves for the fasting (r=0, p=0)
% generalized equilibrium pair (us, xs) of the discrete-time pulsatile
% system, for a desired glycemia target x1_target.
%
% INPUT:
%   dmodel    - discrete-time model struct (from discretize_pulsatile_model.m)
%   x1_target - desired fasting glycemia equilibrium value [mg/dL]
%
% OUTPUT:
%   eq - struct with fields:
%     xs       (7x1) equilibrium state vector
%     us       (scalar) equilibrium pulsatile insulin input [U/min],
%     Ub_cont  (scalar) continuous-equivalent average basal rate [U/min].
%     residual (7x1) residual of the equilibrium equation, should be ~0

Ad  = dmodel.Ad;
Bdu = dmodel.Bdu;
Ed  = dmodel.Ed;
n = size(Ad,1);   % n = 7

M = eye(n) - Ad;

% Build and solve the 5x5 linear system for [x2s,x3s,x4s,x5s,us], with
% x1s = x1_target fixed and moved to the right-hand side.
Lhs = zeros(5,5);
rhs = zeros(5,1);
for i = 1:5
    Lhs(i,1:4) = M(i, 2:5);        % coefficients of x2s,x3s,x4s,x5s
    Lhs(i,5)   = -Bdu(i);          % coefficient of us
    rhs(i)     = Ed(i) - M(i,1)*x1_target;
end

z = Lhs \ rhs;   % z = [x2s; x3s; x4s; x5s; us]

xs = zeros(n,1);
xs(1)   = x1_target;
xs(2:5) = z(1:4);
xs(6)   = 0;   % PA states inactive in this phase
xs(7)   = 0;
us = z(5);

eq.xs = xs;
eq.us = us;
eq.Ub_cont = us * dmodel.dTs / dmodel.Ts;

% Residual check: should be numerically ~0 (used as a debugging aid)
eq.residual = xs - (Ad*xs + Bdu*us + Ed);
end
