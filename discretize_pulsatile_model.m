function dmodel = discretize_pulsatile_model(model, Ts, dTs)
% DISCRETIZE_PULSATILE_MODEL Computes the discrete-time pulsatile
% representation of the continuous glucose-insulin model, following the
% pulsatile discretization scheme of Section III in the article.


A  = model.A;
Bu = model.Bu;
Br = model.Br;
Bp = model.Bp;
E  = model.E;

n = size(A,1);
I = eye(n);

% A is invertible as long as theta1 ~= 0 (glucose effectiveness), which
% holds for all physiologically identified patients in the paper.
Ainv = inv(A);

Ad  = expm(A*Ts);
Bdu = expm(A*(Ts-dTs)) * Ainv * (expm(A*dTs) - I) * Bu;
Bdr = Ainv * (expm(A*Ts) - I) * Br;
Bdp = Ainv * (expm(A*Ts) - I) * Bp;
Ed  = Ainv * (expm(A*Ts) - I) * E;

dmodel.Ad  = Ad;
dmodel.Bdu = Bdu;
dmodel.Bdr = Bdr;
dmodel.Bdp = Bdp;
dmodel.Ed  = Ed;
dmodel.C   = model.C;
dmodel.Ts  = Ts;
dmodel.dTs = dTs;
end
