function [X_full, U_full, t_full] = concat_days(days_cell, Ts)
% CONCAT_DAYS Concatenates a cell array of daily trajectory structs (each
% with fields X (n x Ti+1), U (1 x Ti)), produced by a CHAINED simulation
% (day i+1 starts exactly where day i ended), into one continuous
% full-week trajectory. 

n = length(days_cell);

X_full = days_cell{1}.X(:, 1:end-1);
U_full = days_cell{1}.U;

for i = 2:n-1
    X_full = [X_full, days_cell{i}.X(:, 1:end-1)]; 
    U_full = [U_full, days_cell{i}.U]; 
end

X_full = [X_full, days_cell{n}.X];
U_full = [U_full, days_cell{n}.U];

t_full = (0:size(X_full,2)-1) * Ts;
end
