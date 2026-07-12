function bound = get_iob_bound_at_time(iob, t_abs_min)
% GET_IOB_BOUND_AT_TIME Returns the applicable Insulin-On-Board (IOB)
% upper bound at a given absolute simulation time.

time_of_day = mod(t_abs_min, 1440);   % [min from midnight], in [0,1440)

bound = iob.IOB_night * ones(size(time_of_day));
is_daytime = (time_of_day >= 6*60) & (time_of_day < 22*60);
bound(is_daytime) = iob.IOB_day;
end
