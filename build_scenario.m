function scenario = build_scenario(n_days, Ts)
% BUILD_SCENARIO Builds the full n_days disturbance scenario (meals +
% physical activity).

if mod(n_days,2) ~= 0
    error('build_scenario:oddDays', ...
        ['n_days must be even, since one LMPC iteration is defined as ', ...
         'a 2-day block (workout day + rest day) -- see function help.']);
end

[r, t] = generate_meal_schedule(n_days, Ts);

workout_start_time    = 16*60;  % 16:00, consistent with Fig. 1 of the paper
first_day_is_workout  = true;   % day 0 = workout day, day 1 = rest day, ...
[p, ~] = generate_pa_schedule(n_days, Ts, workout_start_time, first_day_is_workout);

scenario.t  = t;
scenario.r  = r;
scenario.p  = p;
scenario.Ts = Ts;
scenario.n_days = n_days;
scenario.samples_per_day       = round(1440/Ts);
scenario.samples_per_iteration = 2 * scenario.samples_per_day;
scenario.n_iterations           = n_days / 2;
end
