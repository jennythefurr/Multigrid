clear; 

%% Definitions to fiddle with

% Function handles 
isJumpingCoeff = true;
[a_fh, u_fh, f_fh] = get_hands(isJumpingCoeff);

% MG params
ELL = ( 3:11 )';     % Vector of ell values
params.kmin = 1;     % Coarsest grid is N₀ = 2^kmin+1
params.gamma = 2;    % Cycle index for the multigrid cycle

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
    
    % MG params for this ell
    params.ell = ELL(i);            % Finest grid is N𝓁 = 2^ell+1
    params.maxIter = ELL(i) + 15;   % Number of times to iterate multigrid 
    
    Nell = N_ELL(i);                % Number of points per direction on finest grid 
    Gamma = get_GammaMask(Nell);    % Boolean mask with true on boundary
    Lell = get_Lell(a_fh, Nell);    % Fine grid operator

    % Set up finest domain
    [X, Y] = ndgrid(linspace(0,1,Nell), linspace(0,1,Nell));

    % Make U
    Utrue = u_fh(X, Y);                 % True solution
    UGamma_ell = zeros(size(Utrue));
    UGamma_ell(Gamma) = Utrue(Gamma);   % Matrix of boundary values

    % Make F
    Fell = f_fh(X, Y);              % F on interior
    Fell(Gamma) = Utrue(Gamma);     % Known U values on boundary

    %% Calculate MG solution
    U_MG = MG_Galerk(UGamma_ell, Fell, params, a_fh);

    % Warn if error is not zero on boundary
    tol = 1e-15;
    if norm(Utrue(Gamma) - U_MG(Gamma)) > tol
        warning('Nell = %d: boundary error is greater than %.0e\n', Nell, tol)
    end
    
    %% Calculate error and residual
    F_mg = reshape(Lell*U_MG(:), Nell, Nell);

    galerk_err(i) = norm(Utrue(~Gamma) - U_MG(~Gamma)) / norm(Utrue(~Gamma));
    galerk_resid(i) = norm(Fell(~Gamma) - F_mg(~Gamma)) / norm(Fell(~Gamma));
end


%% See how well it worked

% Calculate error reduction factor as estimate is made on finer grids 
ErrFact = NaN(size(ELL));
for i = 2:length(ELL)
    ErrFact(i) = galerk_err(i-1)/galerk_err(i);
end

% Make a pretty table
T_MG = table(N_ELL, galerk_err, ErrFact, galerk_resid);
T_MG.Properties.VariableNames = ["N_ell", "Relative error",...
                                  "Error Reduction", "Relative residual"];
fprintf('\n')
disp(T_MG)


%% Plot true solution and last U_MG calculated
%{
figure(Name="True solution vs mg estimate"); clf

subplot(1,2,1)
surf(X, Y, Utrue, 'EdgeColor', 'none')
title('True solution')
xlabel('x')
ylabel('y')

subplot(1,2,2)
surf(X, Y, U_MG, 'EdgeColor', 'none')
title('MG estimate')
xlabel('x')
ylabel('y')
%}