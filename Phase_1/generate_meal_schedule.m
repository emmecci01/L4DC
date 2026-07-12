function [r, t, cho_amounts] = generate_meal_schedule(n_days, Ts, cho_min, cho_max)
% GENERATE_MEAL_SCHEDULE Builds the carbohydrate intake rate r(t) [g/min]
% for a scenario of n_days days, sampled every Ts minutes.
% This replaces the article fully deterministic version, introducing genuine day-to-day
% variability.

minutes_per_day = 1440;
N = n_days * minutes_per_day / Ts;
if mod(N,1) ~= 0
    error('generate_meal_schedule:badTs', ...
        'Ts must evenly divide 1440 minutes (one day).');
end
N = round(N);
t = (0:N-1) * Ts;
r = zeros(1, N);

meal_times     = [7*60, 12*60, 18*60];   % fixed clock times [min]
meal_durations = [30,    30,    40   ];   % fixed durations [min]

cho_amounts = zeros(n_days, 3);

for day = 0:(n_days-1)
    day_offset = day * minutes_per_day;
    for m = 1:3
        cho_amount = cho_min + (cho_max - cho_min) * rand();
        cho_amounts(day+1, m) = cho_amount;

        t_start  = day_offset + meal_times(m);
        duration = meal_durations(m);
        rate = cho_amount / duration;   % uniform ingestion rate [g/min]

        idx = (t >= t_start) & (t < t_start + duration);
        r(idx) = rate;
    end
end
end
