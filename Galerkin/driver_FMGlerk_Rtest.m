clear; clc

%% Definitions to fiddle with
isJumpingCoeff = false;
[a_fh, u_fh, f_fh] = get_hands(isJumpingCoeff);

% MG params
params.ell = 9;      % Finest grid is N𝓁 = 2^ell+1
params.kmin = 1;     % Coarsest grid is N₀ = 2^kmin+1
params.gamma = 2;    % Cycle index for the multigrid cycle
R = ( 1:8 )';        % Number of MGCYCs in FMG

% Smoothing params
params.nu1 = 2;      % Number of pre-smoothing steps
params.nu2 = 2;      % Number of post-smoothing steps
params.omega = 1;    % Relaxation parameter
params.SMOOTH = @SMOOTH_pointLEX_Galerk; % Smoother handle


%% Set up problem
Nell = 2^params.ell + 1;                % Number of points per direction on finest grid
Gamma = get_GammaMask(Nell);            % Boolean mask with true on boundary
Lell = get_Lell(a_fh, Nell);  % Fine grid operator

% Set up finest domain
x = linspace(0, 1, Nell);
y = linspace(0, 1, Nell);
[X, Y] = ndgrid(x, y);

% Make U
Utrue = u_fh(X, Y);                 % True solution
UGamma_ell = zeros(size(Utrue));
UGamma_ell(Gamma) = Utrue(Gamma);   % Matrix of boundary values

% Make F
Fell = f_fh(X, Y);  % F on interior
Fell(Gamma) = 0;    % Zeros on boundary to start with


%% Make storage
galerk_err = zeros(size(R));
galerk_resid = zeros(size(R));


%% Compute multigrid solution for each r in F
for i = 1:length(R)

    params.r = R(i);

    % Calculate FMG solution for this r
    U_FMG = FMG_Galerk(UGamma_ell, Fell, params, a_fh);

    % Warn if error is not zero on boundary
    tol = 1e-15;
    if norm(Utrue(Gamma) - U_FMG(Gamma)) > tol
        warning('U_FMG boundary error is greater than %.0e', tol)
    end

    % Warn if U_FMG is just zeros
    if norm(U_FMG(~Gamma)) < tol
        warning('U_FMG interior norm is less than %.0e', tol)
    end

    % Calculate error and residual on interior
    F_fmg = reshape(Lell*U_FMG(:), Nell, Nell);
    galerk_err(i) = norm(Utrue(~Gamma) - U_FMG(~Gamma)) / norm(Utrue(~Gamma));
    galerk_resid(i) = norm(Fell(~Gamma) - F_fmg(~Gamma)) / norm(Fell(~Gamma));
end


%% See how well it worked

% Make a pretty table
T_FMG = table(R, galerk_err, galerk_resid);
T_FMG.Properties.VariableNames = ["r", "Relative error", "Relative residual"];
fprintf('\n')
disp(T_FMG)