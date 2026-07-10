function iterations = split_into_iterations(results, scenario)
% SPLIT_INTO_ITERATIONS Splits a single long closed-loop trajectory
% (e.g. the 14-day baseline pZMPC simulation of Phase 3) into individual
% Learning MPC "iterations" (2-day blocks).


Ti = scenario.samples_per_iteration;
n_it = scenario.n_iterations;

iterations = cell(1, n_it);
for i = 1:n_it
    x_start = (i-1)*Ti + 1;
    x_end   = i*Ti + 1;
    u_start = (i-1)*Ti + 1;
    u_end   = i*Ti;

    it.X = results.x(:, x_start:x_end);
    it.U = results.u(:, u_start:u_end);
    it.t = results.t(x_start:x_end) - results.t(x_start);   % local time, starts at 0

    iterations{i} = it;
end
end
