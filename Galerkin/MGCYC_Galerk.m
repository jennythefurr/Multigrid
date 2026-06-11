% MGCYC runs one multigrid cycle 

%   INPUT
% uk         Nₖ²x1 with estimated solution on interior and known u vals on boundary 
% fk         Nₖ²x1 with known f values on interior and known u values on boundary
% params     See below
% SMOOTH_fh  Function handle for the smoother 
% L          L{k} is kth difference operator
% Restrict   Restrict{k} is Nkm1² x Nk² sparse fw restriction operator
% Interp     Interp{k} is Nk² x Nkm1² sparse bilinear interp operator

%   OUTPUT
% ump1       Nₖ²x1 with estimated vals on interior and known vals on boundary  

%   MG params
% kmin       Exponent of coarsest grid N₀ = 2^kmin+1
% ell        Exponent of finest grid Nell = 2^ell+1
% gamma      Multigrid cycle index

%   Smoothing params
% nu1        Number of pre-smoothing steps
% nu2        Number of post-smoothing steps 
% omega      Relaxation parameter 

function ump1 = MGCYC_Galerk( uk, fk, params, L, Restrict, Interp ) 

% Compute stuff based on input 
Nk = sqrt(size(uk,1));     
k = log2(Nk-1);
km1 = k-1; 

% Pre-smooth
ubar = uk;
for iter = 1:params.nu1
    ubar = params.SMOOTH( L{k}, ubar, fk, params.omega );
end 

% Compute fine and coarse grid residual (defect) 
resid_k = fk - L{k}*ubar; 
resid_km1 = Restrict{k}*resid_k; 

% Solve defect equation: Lkm1 * vkm1 = resid_km1
if km1 > params.kmin   % Recurse if km1 is not coarsest level
    vkm1 = zeros(size(resid_km1));
    for g = 1:params.gamma   
        vkm1 = MGCYC_Galerk( vkm1, resid_km1, params, L, Restrict, Interp );
    end
else                   % Solve when km1 is coarsest level
    vkm1 = L{km1} \ resid_km1;
end

% Interpolate correction 
vk = Interp{k} * vkm1; 

% Correct approximation 
ump1 = ubar + vk; 

% Post-smooth
for iter = 1:params.nu2 
    ump1 = params.SMOOTH( L{k}, ump1, fk, params.omega ); 
end 
end