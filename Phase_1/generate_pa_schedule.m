function [p, t] = generate_pa_schedule(n_days, Ts, workout_start_time, first_day_is_workout)
% GENERATE_PA_SCHEDULE Builds the physical activity intensity profile
% p(t) [%VO2max] for a scenario of n_days days, sampled every Ts minutes.

minutes_per_day = 1440;
N = round(n_days * minutes_per_day / Ts);
t = (0:N-1) * Ts;
p = zeros(1, N);

% Workout intensity segments: [duration_min, intensity_%VO2max]
segments = [10, 0.25;
            10, 0.65;
            20, 0.50;
             5, 0.25];

for day = 0:(n_days-1)
    % day is a workout day if it has the same parity as day 0 (when
    % first_day_is_workout is true), alternating every day thereafter
    is_workout_day = (mod(day,2) == 0) == first_day_is_workout;
    if ~is_workout_day
        continue
    end

    day_offset = day * minutes_per_day;
    seg_time = workout_start_time;   % running clock time within the day
    for s = 1:size(segments,1)
        duration  = segments(s,1);
        intensity = segments(s,2);
        t_start = day_offset + seg_time;
        idx = (t >= t_start) & (t < t_start + duration);
        p(idx) = intensity;
        seg_time = seg_time + duration;
    end
end
end
