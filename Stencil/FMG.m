% UelGamma   NℓxNℓ with U values on boundary and zeros on interior
% Fel        NℓxNℓ with F values on interior and zeros on boundary  
% r          Number of MG cycles

%    Problem params
% a     Coeff of -u(i±1, j)
% b     Coeff of -u(i, j±1) 
% c     c = 2*(a+b) is coeff of  u(i, j) 

%    MG params
% kmin  Exponent of coarsest grid N₀ = 2^kmin+1
% gamma Multigrid cycle index

%    Smoothing params
% nu1   Number of pre-smoothing steps
% nu2   Number of post-smoothing steps 
% omega Relaxation parameter 

% S_fun Function handle for the smoother    

function Ufmg = FMG(UelGamma, Fel, r, params, S_fun)

% Define stuff based on inputs 
Nel = size(Fel,1);

% Make ind subset for coarsest grid
step = 2^(params.ell - params.kmin);
N0_inds = 1:step:Nel;

% Get coarse grid problem values
F0 = Fel(N0_inds, N0_inds);
U0Gamma = UelGamma(N0_inds, N0_inds);  
 

%% FMG loop
for k = params.kmin+1 : params.ell

    % Make initial U_FMG matrix on first iteration
    if k == params.kmin+1   
        Ufmg = kronSolve(F0, params, U0Gamma);  
    end

    % Coarse grid is Nk-1 
    Nkm1 = 2^(k-1) + 1; 
    xkm1 = linspace(0, 1, Nkm1);   
    ykm1 = linspace(0, 1, Nkm1);
    [Xkm1, Ykm1] = ndgrid(xkm1, ykm1);

    % Fine grid is Nk
    Nk = 2*Nkm1 - 1;
    xk = linspace(0, 1, Nk);   
    yk = linspace(0, 1, Nk);
    [Xk, Yk] = ndgrid(xk, yk);

    % Subset of 1:Nℓ indices used on Nₖ grid
    step = 2^(params.ell-k);
    Nk_inds = 1:step:Nel;
    Fk = Fel(Nk_inds, Nk_inds); 

    % Get estimate of U on next finest grid
    % test_interp2 says transpose Xkm1 and Ykm1, then transpose Uk0
    Ufmg = interp2(Xkm1', Ykm1', Ufmg, Xk, Yk, 'cubic');
    Ufmg = Ufmg';

    % Enforce boundary conditions
    Gamma_k = get_GammaMask(Nk);
    Uk_Gamma = UelGamma(Nk_inds, Nk_inds);
    Ufmg(Gamma_k) = Uk_Gamma(Gamma_k);
    for iter = 1:r
        Ufmg = MGCYC(Ufmg, Fk, params, S_fun);
    end
end

end