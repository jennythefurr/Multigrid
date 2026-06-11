% SMOOTH_pointRB does one step of GS-RB point-wise smoothing on U
%
% U         Nₖ×Nₖ matrix of the values to be smoothed
% F         Nₖ×Nₖ matrix of outputs such that 1/h²*LₖU ≈ F
% params    struct with coeff of the PDE and the smoothing parameter

function U = SMOOTH_pointRB(U, F, params) 

% Define stuff based on inputs
Nk = size(U,1); 
hkSq = (1/(Nk-1))^2; 

iEven = 2:2:Nk-1;  iOdd = 3:2:Nk-1;
jEven = 2:2:Nk-1;  jOdd = 3:2:Nk-1; 

% Faster to put a branch here than to calculate with unnecessary
% relaxation parameter
if params.omega == 1 
    % Red 1
    U(iEven,jEven) = ( hkSq*F(iEven,jEven) + ...
                       params.a*(U(iEven-1,jEven) + U(iEven+1,jEven)) + ...
                       params.b*(U(iEven,jEven-1) + U(iEven,jEven+1)) )/params.c;
    
    % Red 2
    U(iOdd,jOdd)   = ( hkSq*F(iOdd,jOdd) + ...
                       params.a*(U(iOdd-1,jOdd) + U(iOdd+1,jOdd)) + ...
                       params.b*(U(iOdd,jOdd-1) + U(iOdd,jOdd+1)) )/params.c;

    % Black 1
    U(iEven,jOdd)  = ( hkSq*F(iEven,jOdd) + ...
                        params.a*(U(iEven-1,jOdd) + U(iEven+1,jOdd)) + ...
                        params.b*(U(iEven,jOdd-1) + U(iEven,jOdd+1)) )/params.c;
    
    % Black 2
    U(iOdd,jEven)  = ( hkSq*F(iOdd,jEven) + ...
                        params.a*(U(iOdd-1,jEven) + U(iOdd+1,jEven)) + ...
                        params.b*(U(iOdd,jEven-1) + U(iOdd,jEven+1)) )/params.c;

else
    % Red 1
    Z = ( hkSq*F(iEven,jEven) + ...
          params.a*(U(iEven-1,jEven) + U(iEven+1,jEven)) + ...
          params.b*(U(iEven,jEven-1) + U(iEven,jEven+1)) )/params.c;
    
    U(iEven,jEven) = U(iEven,jEven) + params.omega*(Z - U(iEven,jEven));


    % Red 2
    Z   = ( hkSq*F(iOdd,jOdd) + ...
            params.a*(U(iOdd-1,jOdd) + U(iOdd+1,jOdd)) + ...
            params.b*(U(iOdd,jOdd-1) + U(iOdd,jOdd+1)) )/params.c;
    
    U(iOdd,jOdd) = U(iOdd,jOdd) + params.omega*(Z - U(iOdd,jOdd));


    % Black 1
    Z  = ( hkSq*F(iEven,jOdd) + ...
           params.a*(U(iEven-1,jOdd) + U(iEven+1,jOdd)) + ...
           params.b*(U(iEven,jOdd-1) + U(iEven,jOdd+1)) )/params.c;
   
    U(iEven,jOdd) = U(iEven,jOdd) + params.omega*(Z - U(iEven,jOdd));


    % Black 2
    Z  = ( hkSq*F(iOdd,jEven) + ...
           params.a*(U(iOdd-1,jEven) + U(iOdd+1,jEven)) + ...
           params.b*(U(iOdd,jEven-1) + U(iOdd,jEven+1)) )/c;
    U(iOdd,jEven) = U(iOdd,jEven) + params.omega*(Z - U(iOdd,jEven));

end
end
