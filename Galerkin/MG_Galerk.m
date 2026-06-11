% MG_Galerk computes the standard multigrid solution U_MG on the full grid 
% for the PDE below
%                   -∇⋅(a ∇U(x,y)) = F(x,y)
% with Dirichlet BC 

% INPUT
% UGamma_ell    NℓxNℓ with U values on boundary and zeros on interior
% Fell          NℓxNℓ with known F values on interior and known U values on boundary
% maxIter       Number of times to run MGCYC
% params        Struct with parameters
% SMOOTH_fh     Function handle for smoother
% a_fh          Function handle for coefficient a(x,y)

% OUTPUT
% U_MG       NℓxNℓ with estimated vals on interior and known vals on boundary

function U_MG = MG_Galerk(UGamma_ell, Fell, params, a_fh)

% Define stuff based on inputs
uGamma_ell = UGamma_ell(:);
fell = Fell(:);
Nell = 2^params.ell + 1;
Gamma = get_GammaMask(Nell);

% Get Garliknin stuff
Lell = get_Lell(a_fh, Nell);
[L, Restrict, Interp] = get_Galerks(Lell, params.ell, params.kmin);

% Make a first estimate
u_MG = zeros(size(fell));

for iter = 1:params.maxIter
    u_MG(Gamma) = uGamma_ell(Gamma);
    u_MG = MGCYC_Galerk(u_MG, fell, params, L, Restrict, Interp);
end

U_MG = reshape(u_MG, Nell, Nell);
end