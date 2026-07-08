function [opt, vars] = build_pzmpc_optimizer(dmodel, theta4, N, Umax, Gmin, Gmax, Ymin, Ymax, Q, R, rho_hyper, rho_hypo)
% BUILD_PZMPC_OPTIMIZER Builds a YALMIP optimizer object implementing the
% baseline pulsatile Zone MPC (pZMPC) of Licini et al., IEEE CDC 2024,
% eq. (4), extended with the physical activity (PA) disturbance p(j) in
% the prediction model.
%
% OPTIMIZATION VARIABLES (built into the optimizer):
%   u(1:N)    - insulin input sequence [U/min]
%   ua        - scalar artificial equilibrium input [U/min]
%   d_hyper   - hyperglycemia slack (>=0)
%   d_hypo    - hypoglycemia slack (>=0)
%
% ONLINE PARAMETERS (provided at each call of the returned optimizer):
%   x0        (7x1) current state estimate
%   r_h       (1xN) predicted CHO intake rate over the horizon [g/min]
%   p_h       (1xN) predicted PA intensity over the horizon [%VO2max]
%   iob_h     (1xN) IOB upper bound at each horizon step [U] (time-of-day
%             dependent, computed with get_iob_bound_at_time.m)
%
% INPUT:
%   dmodel     - discrete pulsatile model struct (Ad,Bdu,Bdr,Bdp,Ed,C)
%   theta4     - patient's insulin absorption time constant [min], needed
%                for the IOB expression theta4*(x2+x3) <= IOB_bound
%   N          - prediction/control horizon length (number of steps)
%   Umax       - maximum insulin infusion rate [U/min]
%   Gmin, Gmax - hard glycemia bounds [mg/dL]
%   Ymin, Ymax - soft target-zone bounds [mg/dL]
%   Q, R       - stage cost weights (scalars)
%   rho_hyper, rho_hypo - slack penalty weights (hyperglycemia, hypoglycemia)
%
% OUTPUT:
%   opt  - YALMIP optimizer object. Call as:
%            [u_sol, errorcode] = opt(x0, r_h, p_h, iob_h);
%          u_sol is the optimal input sequence (1xN); in receding-horizon
%          operation only u_sol(1) is applied to the plant.
%          errorcode == 0 means the QP was solved successfully.
%   vars - struct with the YALMIP symbolic variable handles (u, ua,
%          d_hyper, d_hypo, x), kept for inspection/debugging purposes.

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
        x(:,j+1) == Ad*x(:,j) + Bdu*u(j) + Bdr*r_h(j) + Bdp*p_h(j) + Ed]; %#ok<AGROW>
end

% --- Input constraints: u(j) in U, j=0..N-1 ; ua in U ---
constraints = [constraints, 0 <= u <= Umax, 0 <= ua <= Umax];

% --- State constraints: glycemia bounds + IOB bound, for j=1..N
%     (i.e. x(:,2) ... x(:,N+1) in our 1-based indexing) ---
for j = 1:N
    constraints = [constraints, ...
        Gmin <= x(1,j+1) <= Gmax, ...
        theta4*(x(2,j+1) + x(3,j+1)) <= iob_h(j)]; %#ok<AGROW>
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
