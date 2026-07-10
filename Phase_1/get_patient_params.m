function theta = get_patient_params(patient_id)
% GET_PATIENT_PARAMS Returns the physiological model parameters (theta0...theta7)
% for a given virtual patient, as individualized in:
%   Licini et al., "Artificial Pancreas under stable pulsatile Model
%   Predictive Control: including the Physical Activity effect", IEEE CDC
%   2024, Table I.
%
% INPUT:
%   patient_id - integer, patient number (1 to 10 in the original paper)
%
% OUTPUT:
%   theta - struct with fields theta0 ... theta7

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
    otherwise
        error('get_patient_params:unsupportedPatient', ...
            ['Only patient 1 is currently implemented in this project ', ...
             '(single-patient study, see project scope discussion).']);
end
end
