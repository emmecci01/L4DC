function results = generate_fit_trajectory(dmodel, xs, us, CR, r_local, p_local, Ti, dTs)
% GENERATE_FIT_TRAJECTORY Simulates ONE 2-day iteration under a simple,
% NON-OPTIMIZED Functional Insulin Therapy (FIT) policy.

Ad  = dmodel.Ad;
Bdu = dmodel.Bdu;
Bdr = dmodel.Bdr;
Bdp = dmodel.Bdp;
Ed  = dmodel.Ed;
Ts  = dmodel.Ts;
n = size(Ad,1);
Umax = 15;   % [U/min], same hard bound used everywhere else in the project

% --- Constant basal insulin ---
u = us * ones(1, Ti);

% --- Detect meal onsets (rising edges of r_local) and add boluses ---
is_meal_start = false(1, Ti);
is_meal_start(1) = r_local(1) > 0;
for k = 2:Ti
    is_meal_start(k) = (r_local(k) > 0) && (r_local(k-1) == 0);
end
meal_starts = find(is_meal_start);

for i = 1:length(meal_starts)
    k0 = meal_starts(i);
    k1 = k0;
    while k1 < Ti && r_local(k1+1) > 0
        k1 = k1 + 1;
    end
    CHO_amount = sum(r_local(k0:k1)) * Ts;   % total meal size [g]
    bolus_dose = CHO_amount / CR;             % insulin bolus [U]
    bolus_rate = bolus_dose / dTs;             % pulsatile rate [U/min]

    u(k0) = u(k0) + bolus_rate;
    if u(k0) > Umax
        warning('generate_fit_trajectory:overUmax', ...
            'Bolus at step %d exceeds Umax (%.2f > %.2f); clipping.', ...
            k0, u(k0), Umax);
        u(k0) = Umax;
    end
end

% --- Propagate the TRUE open-loop dynamics (no feedback) ---
x = zeros(n, Ti+1);
x(:,1) = xs;
for k = 1:Ti
    x(:,k+1) = Ad*x(:,k) + Bdu*u(k) + Bdr*r_local(k) + Bdp*p_local(k) + Ed;
end

results.x = x;
results.u = u;
results.t = (0:Ti) * Ts;
end
