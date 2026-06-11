% MG uses standard multigrid to compute a solution for a Poisson problem
% with continuous coefficients

% INPUT
% UelGamma   NℓxNℓ with U values on boundary and zeros on interior
% Fel        NℓxNℓ with known outputs on interior and zeros on boundary
% maxIter    Number of times to run MGCYC
% params     Struct with parameters
% SMOOTH_fun Function handle for the smoother

% OUTPUT
% U_MG       NₖxNₖ with estimated vals on interior and known vals on boundary

function U_MG = MG(UelGamma, Fel, maxIter, params, SMOOTH_fun)

% Define stuff based on inputs
Nel = size(Fel,1);
Gamma = get_GammaMask(Nel);
U_MG = zeros(size(Fel));

for iter = 1:maxIter
    U_MG(Gamma) = UelGamma(Gamma);
    U_MG = MGCYC(U_MG, Fel, params, SMOOTH_fun);
end
end