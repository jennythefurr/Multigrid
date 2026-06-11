% FMG_Galerk computes the full multigrid solution U_MG on the full grid 
% for the PDE below
%                   -∇⋅(a ∇U(x,y)) = F(x,y)
% with Dirichlet BC 

% INPUT
% UGamma_ell    NℓxNℓ with zeros on interior and U values on boundary
% Fell          NℓxNℓ with F values on interior and zeros on boundary
% r             Number of times to run MGCYC
% params        Struct with parameters
% SMOOTH_fh     Function handle for smoother
% a_fh          Function handle for coefficient a(x,y)

% OUTPUT
% U_FMG         NℓxNℓ with estimated vals on interior and known vals on boundary

function U_FMG = FMG_Galerk(UGamma_ell, Fell, params, a_fh)

% Define stuff based on inputs
Nell = 2^params.ell+1;

% Get Garliknin stuff
Lell = get_Lell(a_fh, Nell);
[L, Restrict, Interp] = get_Galerks(Lell, params.ell, params.kmin);

%% NEW TO GARGLKING: Restrict F instead of taking a subset
[f, UGamma] = get_fUGamma(Fell, UGamma_ell, Restrict, params.ell, params.kmin);

%% FMG loop
u_fmg = L{params.kmin} \ f{params.kmin};  % Solve on coarsest grid to get first u_fmg

for k = params.kmin : params.ell-1
    % Make coarse and fine meshes
    Nk = 2^k + 1; 
    Nkp1 = 2^(k+1) + 1;
    [Xk, Yk]     = ndgrid( linspace(0,1,Nk),   linspace(0,1,Nk)   );
    [Xkp1, Ykp1] = ndgrid( linspace(0,1,Nkp1), linspace(0,1,Nkp1) );

    % Interpolate U_FMG to Nkp1 grid
    U_FMG = reshape(u_fmg, Nk, Nk);
    U_FMG = interp2(Xk', Yk', U_FMG, Xkp1, Ykp1, 'cubic'); % test_interp2 shows this works
    U_FMG = U_FMG';
    
    % Enforce boundary values on U_FMG estimate for Nkp1 level
    Gamma_kp1 = get_GammaMask(Nkp1);
    U_FMG(Gamma_kp1) = UGamma{k+1};
    
    % Do r steps of MGCYC
    u_fmg = U_FMG(:);
    for iter = 1:params.r
        u_fmg = MGCYC_Galerk(u_fmg, f{k+1}, params, L, Restrict, Interp);
    end
end
U_FMG = reshape(u_fmg, Nell, Nell);
end