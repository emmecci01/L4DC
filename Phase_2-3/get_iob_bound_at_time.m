function bound = get_iob_bound_at_time(iob, t_abs_min)
% GET_IOB_BOUND_AT_TIME Returns the applicable Insulin-On-Board (IOB)
% upper bound at a given absolute simulation time, following the
% day/night distinction of Abuin et al., J. Process Control 2020,
% Section 2.4:
%   IOB[6,22)h  -> daytime bound  (iob.IOB_day)
%   IOB[22,6)h  -> nighttime bound (iob.IOB_night)
%
% Vectorized: t_abs_min can be a scalar or an array (e.g. a full MPC
% prediction horizon), and the function returns a bound of the same size.
%
% INPUT:
%   iob       - IOB design constants struct (see compute_iob_constants.m),
%               with fields IOB_day, IOB_night
%   t_abs_min - absolute simulation time [min] (scalar or array); can
%               exceed 1440 (multiple days), the time-of-day is obtained
%               via modulo 1440
%
% OUTPUT:
%   bound - IOB upper bound [U], same size as t_abs_min

time_of_day = mod(t_abs_min, 1440);   % [min from midnight], in [0,1440)

bound = iob.IOB_night * ones(size(time_of_day));
is_daytime = (time_of_day >= 6*60) & (time_of_day < 22*60);
bound(is_daytime) = iob.IOB_day;
end
