%% MAIN_PHASE1

clear; clc;

thisFileDir = fileparts(mfilename('fullpath'));
outDir = fullfile(thisFileDir, '..', 'Phase_2-3');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

%% 1. Patient selection and continuous-time model
patient_id = 8;
theta = get_patient_params(patient_id);
model = build_continuous_model(theta);

fprintf('=== PHASE 1: patient %d ===\n\n', patient_id);

%% 2. Pulsatile discretization
Ts  = 5;   % sampling time [min]  (Licini et al., CDC 2024, Section V)
dTs = 1;   % pulse duration [min]
dmodel = discretize_pulsatile_model(model, Ts, dTs);

%% 3. Fasting/rest equilibrium at target glycemia
x1_target = 110;   % [mg/dL], within the safety zone [80,150] mg/dL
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
CHOub = 120;   % [g], WORST-CASE meal size now that meals are randomized
               % in [30,120] g 
tau   = 120;   % [min], allowable basal-suspension interval (super-bolus mode)
iob = compute_iob_constants(theta, eq, CHOub, tau);

fprintf('--- IOB design constants ---\n');
fprintf('CR (carb-to-insulin ratio) = %.4f g/U\n', iob.CR);
fprintf('IOBs                       = %.4f U\n', iob.IOBs);
fprintf('IOB[6,22)h  (daytime)      = %.4f U\n', iob.IOB_day);
fprintf('IOB[22,6)h  (nighttime)    = %.4f U\n\n', iob.IOB_night);

%% 5. Meal + physical activity disturbance scenario (7 days = 1 week)
n_days = 7;
seed = 42;   % fixed random seed for reproducibility (see build_scenario.m)
scenario = build_scenario(n_days, Ts, seed);

fprintf('--- Scenario (randomized meals + PA, seed=%d) ---\n', seed);
fprintf('n_days = %d, n_iterations (1 day each) = %d\n', ...
    scenario.n_days, scenario.n_iterations);
fprintf('samples_per_day = %d, samples_per_iteration = %d\n\n', ...
    scenario.samples_per_day, scenario.samples_per_iteration);

fprintf('CHO amounts per meal: min=%.1f g, max=%.1f g, mean=%.1f g (range requested: [30,120] g)\n', ...
    min(scenario.cho_amounts(:)), max(scenario.cho_amounts(:)), mean(scenario.cho_amounts(:)));
if min(scenario.cho_amounts(:)) < 30 || max(scenario.cho_amounts(:)) > 120
    warning('main_phase1:choOutOfRange', ...
        'CHO amounts fall outside the requested [30,120] g range -- check generate_meal_schedule.m');
end

fprintf('Workout days: %d / %d (%.0f%%), target probability 50%%\n', ...
    sum(scenario.workout_days), n_days, 100*mean(scenario.workout_days));
fprintf('Workout day pattern: %s\n\n', mat2str(scenario.workout_days));

%% 6. Save all Phase 1 results for reuse in later phases
outFile = fullfile(outDir, 'phase1_results.mat');
save(outFile, 'patient_id', 'theta', 'model', 'dmodel', ...
     'eq', 'iob', 'x1_target', 'Ts', 'dTs', 'CHOub', 'tau', 'scenario');

fprintf('Phase 1 results saved to %s\n', outFile);
fprintf('=== PHASE 1 complete ===\n');
