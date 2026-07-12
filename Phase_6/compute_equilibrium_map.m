function map = compute_equilibrium_map(dmodel)
% COMPUTE_EQUILIBRIUM_MAP Computes the affine map from a free (scalar)
% equilibrium input ua to the corresponding fasting/rest equilibrium
% state xa and output ya of the discrete pulsatile system.

Ad  = dmodel.Ad;
Bdu = dmodel.Bdu;
Ed  = dmodel.Ed;

% Row 3 (insulin, subcutaneous compartment): x3a*(1-Ad33) = Bdu3*ua
k3 = Bdu(3) / (1 - Ad(3,3));

% Row 2 (insulin, plasma compartment): x2a*(1-Ad22) = Ad23*x3a + Bdu2*ua
k2 = (Ad(2,3)*k3 + Bdu(2)) / (1 - Ad(2,2));

% Row 1 (glycemia): x1a*(1-Ad11) = Ad12*x2a + Ad13*x3a + Bdu1*ua + Ed1
k1 = (Ad(1,2)*k2 + Ad(1,3)*k3 + Bdu(1)) / (1 - Ad(1,1));
c1 = Ed(1) / (1 - Ad(1,1));

map.k1 = k1;
map.c1 = c1;
map.k2 = k2;
map.k3 = k3;
end
