function [opt, vars] = build_lmpc_optimizer(dmodel, theta4, N, Umax, Gmin, Gmax, Ymin, Ymax, Q, R, rho_hyper, rho_hypo, xs, us, Xpooled, Jpooled)
% BUILD_LMPC_OPTIMIZER Builds the YALMIP optimizer object implementing
% the Learning MPC (LMPC).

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
options = sdpsettings('solver','quadprog','verbose',0);
opt = optimizer(constraints, objective, options, {x0, r_h, p_h, iob_h}, u);

vars.u = u;
vars.lambda = lambda;
vars.d_hyper = d_hyper;
vars.d_hypo = d_hypo;
vars.x = x;
end
