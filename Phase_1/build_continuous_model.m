function model = build_continuous_model(theta)
% BUILD_CONTINUOUS_MODEL Builds the continuous-time state-space matrices of
% the physiological glucose-insulin model, including the insulin-independent
% physical activity (PA) subsystem, as defined in eq. (1) of the article.
%
% State vector: x = [x1 x2 x3 x4 x5 x6 x7]'
%
% Continuous-time model:
%   xdot = A*x + Bu*u + Br*r + Bp*p + E
%   y    = C*x
% with:
%   u [U/min]    : insulin infusion rate (control input)
%   r [g/min]    : carbohydrate intake rate (meal disturbance)
%   p [%VO2max]  : physical activity intensity (PA disturbance)
% 
% INPUT:
%   theta - struct with fields theta0...theta7 (from get_patient_params.m)
%
% OUTPUT:
%   model - struct with continuous-time matrices:
%           A (7x7), Bu (7x1), Br (7x1), Bp (7x1), E (7x1), C (1x7)

t0 = theta.theta0;
t1 = theta.theta1;
t2 = theta.theta2;
t3 = theta.theta3;
t4 = theta.theta4;
t5 = theta.theta5;
t6 = theta.theta6;
t7 = theta.theta7;

% State matrix A (7x7)
A = [ -t1,     -t2,      0,     t3,      0,    -t6,      0;
        0,   -1/t4,   1/t4,      0,      0,      0,      0;
        0,       0,  -1/t4,      0,      0,      0,      0;
        0,       0,      0,  -1/t5,   1/t5,      0,      0;
        0,       0,      0,      0,  -1/t5,      0,      0;
        0,       0,      0,      0,      0,  -1/t7,   1/t7;
        0,       0,      0,      0,      0,      0,  -1/t7 ];

Bu = [0; 0; 1/t4; 0; 0; 0; 0];   % insulin input distribution vector
Br = [0; 0; 0; 0; 1/t5; 0; 0];   % meal (CHO) input distribution vector
Bp = [0; 0; 0; 0; 0; 0; 1/t7];   % physical activity input distribution vector
E  = [t0; 0; 0; 0; 0; 0; 0];     % constant (affine) term: basal endogenous
                                  % glucose production

C  = [1 0 0 0 0 0 0];            % output equation: y = x1 (glycemia)

model.A  = A;
model.Bu = Bu;
model.Br = Br;
model.Bp = Bp;
model.E  = E;
model.C  = C;
end
