function [p, t, workout_days] = generate_pa_schedule(n_days, Ts, workout_start_time, pa_probability, scale_min, scale_max)
% GENERATE_PA_SCHEDULE Builds the physical activity intensity profile
% p(t) [%VO2max] for a scenario of n_days days, sampled every Ts minutes.
% The workout START TIME and DURATION are still fixed every workout day,
% but each day independently has a workout with a 0.5 probability and when 
% a workout occurs, the WHOLE 4-phase intensity profile is scaled by a 
% random factor drawn uniformly in [scale_min, scale_max].

if nargin < 5, scale_min = 0.6; end
if nargin < 6, scale_max = 1.4; end

minutes_per_day = 1440;
N = round(n_days * minutes_per_day / Ts);
t = (0:N-1) * Ts;
p = zeros(1, N);

% Base workout intensity segments: [duration_min, base_intensity_%VO2max]
base_segments = [10, 0.25;
                  10, 0.65;
                  20, 0.50;
                   5, 0.25];

workout_days = false(1, n_days);

for day = 0:(n_days-1)
    is_workout_day = rand() < pa_probability;
    workout_days(day+1) = is_workout_day;
    if ~is_workout_day
        continue
    end

    scale = scale_min + (scale_max - scale_min) * rand();

    day_offset = day * minutes_per_day;
    seg_time = workout_start_time;
    for s = 1:size(base_segments,1)
        duration  = base_segments(s,1);
        intensity = min(1.0, base_segments(s,2) * scale);   % cap at 100% VO2max
        t_start = day_offset + seg_time;
        idx = (t >= t_start) & (t < t_start + duration);
        p(idx) = intensity;
        seg_time = seg_time + duration;
    end
end
end
