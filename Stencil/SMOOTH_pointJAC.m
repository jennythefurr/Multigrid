% SMOOTH_pointJAC does one step of ω-Jacobi point-wise smoothing on U
%
% U         Nₖ×Nₖ matrix of the values to be smoothed
% F         Nₖ×Nₖ matrix of outputs such that 1/h²*LₖU ≈ F
% params    struct with coeff of the PDE and the smoothing parameter

function U = SMOOTH_pointJAC(U, F, params)

% Define stuff based on inputs
Nk = size(U,1); 
hkSq = (1/(Nk-1))^2; 

ii = 2:Nk-1;  
jj = ii;

if params.omega == 1
    U(ii,jj) = hkSq*F(ii,jj) + params.a*U(ii-1,jj) + params.a*U(ii+1,jj)...
                             + params.b*U(ii,jj-1) + params.b*U(ii,jj+1);
    U(ii,jj) = U(ii,jj)/params.c;
else
    Z = hkSq*F(ii,jj) + params.a*U(ii-1,jj) + params.a*U(ii+1,jj)...
                      + params.b*U(ii,jj-1) + params.b*U(ii,jj+1);
    Z = Z/params.c;
    U(ii,jj) = U(ii,jj) + params.omega*(Z - U(ii,jj));
end

end