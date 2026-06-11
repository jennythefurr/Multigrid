clear; clc

%% Definitions to fiddle with

% Function handles 
isJumpingCoeff = true;
[a_fh, u_fh, f_fh] = get_hands(isJumpingCoeff);

% MG params
ELL = ( 3:11 )';      % Vector of ell values
params.kmin = 1;     % Coarsest grid is N₀ = 2^kmin+1
params.gamma = 2;    % Cycle index for the multigrid cycle
params.r = 10;        % Number of MGCYCs in FMG -- THREE TIMES LARGER WHEN GALERKING

% Smoothing params
params.nu1 = 2;      % Number of pre-smoothing steps
params.nu2 = 2;      % Number of post-smoothing steps
params.omega = 1;    % Relaxation parameter
params.SMOOTH = @SMOOTH_pointLEX_Galerk; % Smoother handle


%% Make storage
galerk_err = zeros(size(ELL));
galerk_resid = zeros(size(ELL));

%% Compute multigrid solution for each ell in ELL
N_ELL = 2.^ELL + 1;  % Vector of Nell values for each ell 

for i = 1:length(ELL)

    %% Setup problem for this ell

    % MG param
    params.ell = ELL(i);         % Finest grid is N𝓁 = 2^ell+1

    Nell = N_ELL(i);                        % Number of points per direction on finest grid
    Gamma = get_GammaMask(Nell);            % Boolean mask with true on boundary
    Lell = get_Lell(a_fh, Nell);  % Fine grid operator

    % Set up finest domain
    [X, Y] = ndgrid(linspace(0,1,Nell), linspace(0,1,Nell));

    % Make U
    Utrue = u_fh(X, Y);                 % True solution
    UGamma_ell = zeros(size(Utrue));
    UGamma_ell(Gamma) = Utrue(Gamma);   % Matrix of boundary values

    % Make F
    Fell = f_fh(X, Y);  % F on interior
    Fell(Gamma) = 0;    % Zeros on boundary to start with

    %% Calculate FMG solution
    U_FMG = FMG_Galerk(UGamma_ell, Fell, params, a_fh); 

    % Warn if error is not zero on boundary
    tol = 1e-15;
    if norm(Utrue(Gamma) - U_FMG(Gamma)) > tol
        warning('Nell = %d boundary error is greater than %.0e', Nell, tol)
    end

    %% Calculate error and residual on interior
    F_fmg = reshape(Lell*U_FMG(:), Nell, Nell);

    galerk_err(i) = norm(Utrue(~Gamma) - U_FMG(~Gamma)) / norm(Utrue(~Gamma));
    galerk_resid(i) = norm(Fell(~Gamma) - F_fmg(~Gamma)) / norm(Fell(~Gamma));
end


%% See how well it worked

% Calculate error reduction factor as estimate is made on finer grids 
ErrFact = NaN(size(ELL));
for i = 2:length(ELL)
    ErrFact(i) = galerk_err(i-1)/galerk_err(i);
end

% Make a pretty table
T_FMG = table(N_ELL, galerk_err, ErrFact, galerk_resid);
T_FMG.Properties.VariableNames = ["N_ell", "Relative error",...
                                  "Error Reduction", "Relative residual"];
fprintf('\n')
disp(T_FMG)

%% Plot true solution and last U_FMG calculated

figure(Name="True solution vs fmg estimate"); clf

subplot(1,2,1)
title('True solution')
surf(X, Y, Utrue, 'EdgeColor', 'none')
xlabel('x')
ylabel('y')

subplot(1,2,2)
title('FMG estimate')
surf(X, Y, U_FMG, 'EdgeColor', 'none')
xlabel('x')
ylabel('y')