function theta = get_patient_params(patient_id)
% GET_PATIENT_PARAMS Returns the physiological model parameters (theta0...theta7)
% for a given virtual patient, as individualized in:
%   Licini et al., "Artificial Pancreas under stable pulsatile Model
%   Predictive Control: including the Physical Activity effect", IEEE CDC
%   2024, Table I.

switch patient_id
    case 1
        theta.theta0 = 1.7674;
        theta.theta1 = 0.0044;
        theta.theta2 = 59.3372;
        theta.theta3 = 3.0974;
        theta.theta4 = 56.0072;
        theta.theta5 = 29.1351;
        theta.theta6 = 1.5573;
        theta.theta7 = 5.4441;
    case 3
        % Sampled Safe Set augmented not at every iteration
        theta.theta0 = 1.5972;
        theta.theta1 = 0.0043;
        theta.theta2 = 41.2591;
        theta.theta3 = 2.8372;
        theta.theta4 = 52.206;
        theta.theta5 = 32.8563;
        theta.theta6 = 1.2914;
        theta.theta7 = 3.3443;
    case 8
        % Farthest from patient 1 (normalized distance 1.35) 
        theta.theta0 = 1.4514;
        theta.theta1 = 0.0051;
        theta.theta2 = 41.0676;
        theta.theta3 = 4.6739;
        theta.theta4 = 50.0135;
        theta.theta5 = 32.3100;
        theta.theta6 = 2.0324;
        theta.theta7 = 18.0647;
     case 'mariachiara'
        % Mariachiara's own parameters
        theta.theta0 = 1.4460;
        theta.theta1 = 0.0040;
        theta.theta2 = 64.8760;
        theta.theta3 = 6.5012;
        theta.theta4 = 50.2567;
        theta.theta5 = 27.9180;
        theta.theta6 = 1.6364;
        theta.theta7 = 5.7052;
    otherwise
        error('get_patient_params:unsupportedPatient', ...
            ['Only patients 1 (reference), patient 3 (not agumented SS), 8 ', ...
             '(farthest from 1) and Mariachiara are currently implemented in this project.']);
end
end
