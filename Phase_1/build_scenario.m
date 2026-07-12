function scenario = build_scenario(n_days, Ts, seed)
% BUILD_SCENARIO Builds the full n_days disturbance scenario (meals + PA)
% with RANDOMIZED day-to-day variability (see generate_meal_schedule.m
% and generate_pa_schedule.m), and packages it together with the
% "iteration" partitioning used by the Learning MPC framework.


if nargin < 3
    seed = 42;
end
rng(seed);

cho_min = 30; cho_max = 120;     % [g], randomization range per meal
workout_start_time = 16*60;       % 16:00, unchanged from before
pa_probability = 0.5;             % independent daily probability

[r, t, cho_amounts] = generate_meal_schedule(n_days, Ts, cho_min, cho_max);
[p, ~, workout_days] = generate_pa_schedule(n_days, Ts, workout_start_time, pa_probability);

scenario.t  = t;
scenario.r  = r;
scenario.p  = p;
scenario.Ts = Ts;
scenario.n_days = n_days;
scenario.samples_per_day       = round(1440/Ts);
scenario.samples_per_iteration = scenario.samples_per_day;   % 1 day
scenario.n_iterations          = n_days;
scenario.seed = seed;
scenario.cho_amounts = cho_amounts;
scenario.workout_days = workout_days;
end
