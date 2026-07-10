function iob = compute_iob_constants(theta, eq, CHOub, tau)
% COMPUTE_IOB_CONSTANTS Computes the Insulin-On-Board (IOB) design
% constants used in the state constraint set X(k) of the pZMPC, following
% Abuin et al., Journal of Process Control 92 (2020), Section 2.4:

CR = theta.theta2 / theta.theta3;

xs = eq.xs;
IOBs = theta.theta4 * (xs(2) + xs(3));

IOB_day   = IOBs + CHOub/CR + tau*eq.Ub_cont;
IOB_night = IOBs;

iob.CR        = CR;
iob.IOBs      = IOBs;
iob.IOB_day   = IOB_day;
iob.IOB_night = IOB_night;
end
