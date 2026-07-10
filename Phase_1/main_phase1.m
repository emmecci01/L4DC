%% MAIN_PHASE1

clear; clc;

thisFileDir = fileparts(mfilename('fullpath'));
outDir = fullfile(thisFileDir, '..', 'Phase_2-3');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

%% 1. Patient selection and continuous-time model
patient_id = 1;
theta = get_patient_params(patient_id);
model = build_continuous_model(theta);

fprintf('=== PHASE 1: patient %d ===\n\n', patient_id);

%% 2. Pulsatile discretization
Ts  = 5;   % sampling time [min]  (Licini et al., CDC 2024, Section V)
dTs = 1;   % pulse duration [min]
dmodel = discretize_pulsatile_model(model, Ts, dTs);

%% 3. Fasting/rest equilibrium at target glycemia
x1_target = 110;   % [mg/dL], within the safety zone [70,140] mg/dL
eq = compute_pulsatile_equilibrium(dmodel, x1_target);

fprintf('--- Equilibrium (x1s = %.1f mg/dL) ---\n', x1_target);
fprintf('xs = [%.6f  %.6f  %.6f  %.6f  %.6f  %.6f  %.6f]''\n', eq.xs);
fprintf('us  (pulsatile ON-pulse rate)      = %.6f U/min\n', eq.us);
fprintf('Ub  (continuous-equivalent basal)  = %.6f U/min\n', eq.Ub_cont);
fprintf('Max |residual| of equilibrium eq.  = %.2e (expect ~0)\n', max(abs(eq.residual)));

ratio_check = eq.us / eq.Ub_cont;
fprintf('Ratio us/Ub_cont = %.4f  (expected Ts/dTs = %.4f)\n\n', ...
    ratio_check, Ts/dTs);
if abs(ratio_check - Ts/dTs) > 1e-6
    warning('main_phase1:ratioMismatch', ...
        'Duty-cycle sanity check failed: check the discretization formulas.');
end

%% 4. IOB constraint constants
CHOub = 80;    % [g], largest meal (dinner) in the replicated scenario
tau   = 120;   % [min], allowable basal-suspension interval (super-bolus mode)
iob = compute_iob_constants(theta, eq, CHOub, tau);

fprintf('--- IOB design constants ---\n');
fprintf('CR (carb-to-insulin ratio) = %.4f g/U\n', iob.CR);
fprintf('IOBs                       = %.4f U\n', iob.IOBs);
fprintf('IOB[6,22)h  (daytime)      = %.4f U\n', iob.IOB_day);
fprintf('IOB[22,6)h  (nighttime)    = %.4f U\n\n', iob.IOB_night);

%% 5. Meal + physical activity disturbance scenario (14 days)
n_days = 14;
scenario = build_scenario(n_days, Ts);

fprintf('--- Scenario (meals + PA) ---\n');
fprintf('n_days = %d, n_iterations (2-day blocks) = %d\n', ...
    scenario.n_days, scenario.n_iterations);
fprintf('samples_per_day = %d, samples_per_iteration = %d\n\n', ...
    scenario.samples_per_day, scenario.samples_per_iteration);

% Sanity check 1: total CHO on day 1 must equal 60+60+80 = 200 g
day1_idx = scenario.t < 1440;
cho_day1 = sum(scenario.r(day1_idx)) * Ts;
fprintf('Total CHO on day 1: %.2f g (expected 200 g)\n', cho_day1);
if abs(cho_day1 - 200) > 1e-9
    warning('main_phase1:choMismatch', ...
        'Unexpected total CHO on day 1 -- check generate_meal_schedule.m');
end

% Sanity check 2: number of workout days must equal n_days/2
p_by_day = reshape(scenario.p, scenario.samples_per_day, n_days);
workout_days = any(p_by_day > 0, 1);
fprintf('Number of workout days: %d (expected %d)\n', ...
    sum(workout_days), n_days/2);

% Sanity check 3: perfect workout/rest alternation (no two consecutive
% workout or rest days)
alternation_ok = all(diff(double(workout_days)) ~= 0);
fprintf('Perfect workout/rest alternation: %d (1 = true)\n\n', alternation_ok);

%% 6. Save all Phase 1 results for reuse in later phases

outFile = fullfile(outDir, 'phase1_results.mat');
save(outFile, 'patient_id', 'theta', 'model', 'dmodel', ...
     'eq', 'iob', 'x1_target', 'Ts', 'dTs', 'CHOub', 'tau', 'scenario');
 
fprintf('Phase 1 results saved to %s\n', outFile);
fprintf('=== PHASE 1 complete ===\n');
outFile = fullfile(outDir, 'phase1_results.mat');

save(outFile, 'patient_id', 'theta', 'model', 'dmodel', ...
     'eq', 'iob', 'x1_target', 'Ts', 'dTs', 'CHOub', 'tau', 'scenario');

fprintf('Phase 1 results saved to %s\n', outFile);
fprintf('=== PHASE 1 complete ===\n');
