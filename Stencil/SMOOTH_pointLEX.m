% SMOOTH_pointLEX does one step of GS-LEX point-wise smoothing on U
%
% U         Nₖ×Nₖ matrix of the values to be smoothed
% F         Nₖ×Nₖ matrix of outputs such that 1/h²*LₖU ≈ F
% params    struct with coeff of the PDE and the smoothing parameter

function U = SMOOTH_pointLEX(U, F, params) 

% Define stuff based on inputs
Nk = size(U,1); 
hkSq = (1/(Nk-1))^2; 

if params.omega == 1
    for i = 2:Nk-1
        for j = 2:Nk-1
            U(i,j) = hkSq*F(i,j) + params.a*U(i-1,j) + params.a*U(i+1,j)...
                                 + params.b*U(i,j-1) + params.b*U(i,j+1);
            U(i,j) = U(i,j)/params.c;
        end
    end
else
    Z = U;
    for i = 2:Nk-1
        for j = 2:Nk-1
            Z(i,j) = hkSq*F(i,j) + params.a*U(i-1,j) + params.a*U(i+1,j)...
                                 + params.b*U(i,j-1) + params.b*U(i,j+1);
            Z(i,j) = Z(i,j)/params.c;
            
        end
    end
    U = U + params.omega*(Z - U);
end

end