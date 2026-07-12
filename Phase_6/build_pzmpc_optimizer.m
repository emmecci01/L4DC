function [opt, vars] = build_pzmpc_optimizer(dmodel, theta4, N, Umax, Gmin, Gmax, Ymin, Ymax, Q, R, rho_hyper, rho_hypo)
% BUILD_PZMPC_OPTIMIZER Builds a YALMIP optimizer object implementing the
% baseline pulsatile Zone MPC (pZMPC), extended with the physical activity (PA) disturbance p(j) in
% the prediction model.

Ad  = dmodel.Ad;
Bdu = dmodel.Bdu;
Bdr = dmodel.Bdr;
Bdp = dmodel.Bdp;
Ed  = dmodel.Ed;
n = size(Ad,1);

map = compute_equilibrium_map(dmodel);

% --- Decision variables ---
u       = sdpvar(1,N);
ua      = sdpvar(1,1);
d_hyper = sdpvar(1,1);
d_hypo  = sdpvar(1,1);

% --- Online parameters ---
x0    = sdpvar(n,1);
r_h   = sdpvar(1,N);
p_h   = sdpvar(1,N);
iob_h = sdpvar(1,N);

% --- State prediction (x(:,j) corresponds to paper's x(j-1), so that
%     x(:,1) = x(0) = x0, ..., x(:,N+1) = x(N) ) ---
x = sdpvar(n, N+1);
constraints = [x(:,1) == x0];
for j = 1:N
    constraints = [constraints, ...
        x(:,j+1) == Ad*x(:,j) + Bdu*u(j) + Bdr*r_h(j) + Bdp*p_h(j) + Ed]; 
end

% --- Input constraints: u(j) in U, j=0..N-1 ; ua in U ---
constraints = [constraints, 0 <= u <= Umax, 0 <= ua <= Umax];

% --- State constraints: glycemia bounds + IOB bound, for j=1..N
%     (i.e. x(:,2) ... x(:,N+1) in our 1-based indexing) ---
for j = 1:N
    constraints = [constraints, ...
        Gmin <= x(1,j+1) <= Gmax, ...
        theta4*(x(2,j+1) + x(3,j+1)) <= iob_h(j)]; 
end

% --- Terminal equilibrium constraint (affine substitution) ---
x1a = map.k1*ua + map.c1;
x2a = map.k2*ua;
x3a = map.k3*ua;
ya  = x1a;   % ya = x1,a, as in the paper

constraints = [constraints, ...
    x(1,N+1) == x1a, x(2,N+1) == x2a, x(3,N+1) == x3a];

% --- Soft target-zone constraint on ya ---
constraints = [constraints, ...
    Ymin - d_hypo <= ya, ya <= Ymax + d_hyper, ...
    d_hypo >= 0, d_hyper >= 0];

% --- Cost function (eq. 4 of the paper) ---
Vdyn = 0;
for j = 1:N
    Vdyn = Vdyn + Q*(x(1,j) - ya)^2 + R*(u(j) - ua)^2;
end
Vs = rho_hyper*d_hyper^2 + rho_hypo*d_hypo^2;
objective = Vdyn + Vs;

% --- Build the optimizer object (QP, solved with quadprog) ---
options = sdpsettings('solver','quadprog','verbose',0);
opt = optimizer(constraints, objective, options, {x0, r_h, p_h, iob_h}, u);

vars.u = u;
vars.ua = ua;
vars.d_hyper = d_hyper;
vars.d_hypo = d_hypo;
vars.x = x;
end
