%   INPUT
% UGamma_ell    Nell × Nell matrix with U values on boundary and zeros on interior
% Fell          Nell × Nell matrix with known F values on interior and zeros on boundary
% Restrict      ell × 1 cell with restriction operators
% ell           Finest grid has N𝓁 = 2^ell+1 points per direction
% kmin          Coarsest grid has N₀ = 2^kmin+1
%
%   OUTPUT
% f         ell×1 cell such that f{k} is Nk²×1 with F on interior and U on boundary
% UGamma    ell×1 cell such that UGamma{k} is a vector of boundary values

function [f, UGamma] = get_fUGamma(Fell, UGamma_ell, Restrict, ell, kmin)

% Initialize f and UGamma
f = cell(ell,1);
f{ell} = Fell(:);
UGamma = cell(ell,1);

% Restrict to calculate interior of each f
for k = ell : -1 : kmin+1
    f{k-1} = Restrict{k} * f{k};
end

% Store UGamma and put boundary values on f
for k = kmin : ell

    % Define stuff for this level
    Gamma = get_GammaMask(2^k+1);
    nkstep = 2^(ell-k);
    Nk_inds = 1 : nkstep : (2^ell+1);

    % Get subset of UGamma_ell for this level 
    UGamma_ell_subset = UGamma_ell(Nk_inds, Nk_inds);

    % Store and place boundary values
    UGamma{k} = UGamma_ell_subset(Gamma);
    f{k}(Gamma) = UGamma{k};
end
end