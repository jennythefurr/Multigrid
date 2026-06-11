% MGCYC runs one multigrid cycle 

% INPUT
% Uk         NₖxNₖ with estimated vals on interior and known vals on boundary 
% Fk         NₖxNₖ with known outputs on interior and zeros on boundary 
% params     Struct with parameters (see below)
% SMOOTH_fun Function handle for the smoother 

% OUTPUT
% Ump1       NₖxNₖ with estimated vals on interior and known vals on boundary  

%    Problem params
% a          Coeff of -u(i±1, j)
% b          Coeff of -u(i, j±1) 
% c          c = 2*(a+b) is coeff of  u(i, j) 

%    MG params
% kmin       Exponent of coarsest grid  N₀ = 2^kmin+1
% ell        Exponent of finest grid Nell = 2^ell+1
% gamma      Multigrid cycle index

%    Smoothing params
% nu1        Number of pre-smoothing steps
% nu2        Number of post-smoothing steps 
% omega      Relaxation parameter 


function Ump1 = MGCYC(Uk, Fk, params, SMOOTH_fun) 

% Compute stuff based on input 
Nk = size(Uk,1);     
k = log2(Nk-1);
km1 = k-1;
hkSq = (1/(Nk-1))^2;   

% Pre-smooth
Ubar = Uk;
for iter = 1:params.nu1
    Ubar = SMOOTH_fun(Ubar, Fk, params);
end

% Compute fine and coarse grid residual (defect) 
D = get_diffMat(Nk); % Nk x Nk
Lk_Ubar = 1/hkSq * (params.a*D*Ubar + params.b*Ubar*D); 
Resid_k = Fk - Lk_Ubar;
Resid_km1 = transfer_Restrict_fw(Resid_k);

% Solve defect equation: Lkm1 * vkm1 = resid_km1
if km1 > params.kmin   % Recurse if km1 is not coarsest level
    Vkm1 = zeros(size(Resid_km1));
    for g = 1:params.gamma   
        Vkm1 = MGCYC(Vkm1, Resid_km1, params, SMOOTH_fun);
    end  
else                   % Solve when km1 is coarsest level            
    Vkm1 = kronSolve(Resid_km1, params); 
end

% Interpolate correction 
Vk = transfer_Interp_bl(Vkm1); 

% Correct approximation 
Ump1 = Ubar + Vk; 

% Post-smooth 
for iter = 1:params.nu2 
    Ump1 = SMOOTH_fun(Ump1, Fk, params); 
end 
end