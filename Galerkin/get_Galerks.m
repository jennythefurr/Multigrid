% INPUT
% Lell      Nell² × Nell² finite difference operator Lell * uell = fell
% ell       Finest grid has N𝓁 = 2^ell+1 points per direction
%
% OUTPUT
% L         L{k} is Nk² x Nk² difference operator L{k} * uk = fk 
% Restrict  Restrict{k} is Nkm1² x Nk² sparse full weight restrict operator
% Interp    Interp{k} is Nk² x Nkm1² sparse bilinear interp operator

function [L, Restrict, Interp] = get_Galerks(Lell, ell, kmin)

% Define stuff based on inputs
N = 2.^(1:ell)+1;

% Initialize storage
L = cell(ell,1);
Restrict = cell(ell,1);
Interp = cell(ell,1);

% Put Lell in ell-th spot in L
L{ell} = Lell;

% Make Glalerkin operators: Lʜ = Iₕᴴ Lₕ Iʜʰ
for k = ell: -1 : kmin+1
    Interp{k}   = get_Interp(N(k));
    Restrict{k} = get_Restrict(N(k));
    L{k-1} = Restrict{k} * L{k} * Interp{k};
end
end