function [r, t] = generate_meal_schedule(n_days, Ts)
% GENERATE_MEAL_SCHEDULE Builds the carbohydrate intake rate r(t) [g/min]
% for a scenario of n_days days, sampled every Ts minutes

minutes_per_day = 1440;
N = n_days * minutes_per_day / Ts;
if mod(N,1) ~= 0
    error('generate_meal_schedule:badTs', ...
        'Ts must evenly divide 1440 minutes (one day).');
end
N = round(N);
t = (0:N-1) * Ts;
r = zeros(1, N);

% Meal definitions: [start_time_of_day_min, CHO_amount_g, duration_min]
meals = [ 7*60,  60, 30;
         12*60,  60, 30;
         18*60,  80, 40];

for day = 0:(n_days-1)
    day_offset = day * minutes_per_day;
    for m = 1:size(meals,1)
        t_start = day_offset + meals(m,1);
        cho_amount = meals(m,2);
        duration   = meals(m,3);
        rate = cho_amount / duration;   % uniform ingestion rate [g/min]
        idx = (t >= t_start) & (t < t_start + duration);
        r(idx) = rate;
    end
end
end
