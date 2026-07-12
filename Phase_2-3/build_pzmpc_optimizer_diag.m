function [opt, vars] = build_pzmpc_optimizer_diag(dmodel, theta4, N, Umax, Gmin, Gmax, Ymin, Ymax, Q, R, rho_hyper, rho_hypo, iob_penalty_weight)
% BUILD_PZMPC_OPTIMIZER_DIAG DIAGNOSTIC-ONLY version of
% build_pzmpc_optimizer.m. All previously HARD constraints that are
% suspected of causing the infeasibilities observed with the new
% randomized (up to 120g) meal scenario are converted to SOFT constraints
% with their own tracked slack variables:
%   - Gmin/Gmax glycemia bounds -> slacks dG_lo(j), dG_hi(j), j=1..N
%   - IOB bound                 -> slack dIOB(j), j=1..N
%   - Terminal equilibrium      -> slack dT (3x1)
%
% This optimizer is ALWAYS FEASIBLE (nothing can make it infeasible
% anymore), which is exactly the point: instead of getting a binary
% "infeasible" flag with no information about WHY, we get back the exact
% magnitude of each slack at every step, which tells us precisely which
% original hard constraint would have been violated, and by how much.
%
% DO NOT use this optimizer for real control -- it is for one-off
% diagnostic runs only (see main_diag_infeasibility.m).
%
% INPUT: same as build_pzmpc_optimizer.m, minus xs/us (not needed here
% since we are not tracking a stage cost, only checking feasibility),
% plus:
%   iob_penalty_weight - scalar penalty weight applied to ALL slacks
%                        (kept equal across slack types so that none is
%                        artificially favored/disfavored in the diagnosis)
%
% OUTPUT:
%   opt  - YALMIP optimizer object. Call as:
%            [u_sol, dG_lo_sol, dG_hi_sol, dIOB_sol, dT_sol] = ...
%                opt(x0, r_h, p_h, iob_h);
%   vars - struct with YALMIP variable handles, for inspection

Ad  = dmodel.Ad;
Bdu = dmodel.Bdu;
Bdr = dmodel.Bdr;
Bdp = dmodel.Bdp;
Ed  = dmodel.Ed;
n = size(Ad,1);

map = compute_equilibrium_map(dmodel);

u  = sdpvar(1,N);
ua = sdpvar(1,1);
d_hyper = sdpvar(1,1);
d_hypo  = sdpvar(1,1);

% Diagnostic slacks
dG_lo = sdpvar(1,N);
dG_hi = sdpvar(1,N);
dIOB  = sdpvar(1,N);
dT    = sdpvar(3,1);

x0    = sdpvar(n,1);
r_h   = sdpvar(1,N);
p_h   = sdpvar(1,N);
iob_h = sdpvar(1,N);

x = sdpvar(n, N+1);
constraints = [x(:,1) == x0];
for j = 1:N
    constraints = [constraints, ...
        x(:,j+1) == Ad*x(:,j) + Bdu*u(j) + Bdr*r_h(j) + Bdp*p_h(j) + Ed]; %#ok<AGROW>
end

constraints = [constraints, 0 <= u <= Umax, 0 <= ua <= Umax];

% SOFTENED state + IOB constraints, one slack pair per horizon step
constraints = [constraints, dG_lo >= 0, dG_hi >= 0, dIOB >= 0];
for j = 1:N
    constraints = [constraints, ...
        Gmin - dG_lo(j) <= x(1,j+1), x(1,j+1) <= Gmax + dG_hi(j), ...
        theta4*(x(2,j+1) + x(3,j+1)) <= iob_h(j) + dIOB(j)]; %#ok<AGROW>
end

x1a = map.k1*ua + map.c1;
x2a = map.k2*ua;
x3a = map.k3*ua;
ya  = x1a;

% SOFTENED terminal equilibrium constraint
constraints = [constraints, dT >= 0, ...
    -dT(1) <= x(1,N+1)-x1a <= dT(1), ...
    -dT(2) <= x(2,N+1)-x2a <= dT(2), ...
    -dT(3) <= x(3,N+1)-x3a <= dT(3)];

constraints = [constraints, ...
    Ymin - d_hypo <= ya, ya <= Ymax + d_hyper, ...
    d_hypo >= 0, d_hyper >= 0];

Vdyn = 0;
for j = 1:N
    Vdyn = Vdyn + Q*(x(1,j) - ya)^2 + R*(u(j) - ua)^2;
end
Vs = rho_hyper*d_hyper^2 + rho_hypo*d_hypo^2;

% All diagnostic slacks penalized EQUALLY and heavily, so the solver only
% uses them when truly unavoidable, and none is favored over another.
Vdiag = iob_penalty_weight * ( sum(dG_lo.^2) + sum(dG_hi.^2) + sum(dIOB.^2) + sum(dT.^2) );

objective = Vdyn + Vs + Vdiag;

options = sdpsettings('solver','quadprog','verbose',0);
opt = optimizer(constraints, objective, options, {x0, r_h, p_h, iob_h}, ...
    {u, dG_lo, dG_hi, dIOB, dT});

vars.u = u; vars.dG_lo = dG_lo; vars.dG_hi = dG_hi; vars.dIOB = dIOB; vars.dT = dT;
end
