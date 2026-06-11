clear; 

% -aUxx - bUyy = F

%% Stuff to fiddle with

% Problem params
params.a = 0.01;                      % a is coeff of -u(i±1, j)
params.b = 1;                      % b is coeff of -u(i, j±1) 
params.c = 2*(params.a+params.b);  % c is coeff of  u(i, j) 

% MG params
params.gamma = 1;    % Cycle index for the multigrid cycle
params.kmin = 1;     % Coarsest grid is N₀ = 2^kmin+1
ellMax = 10;         % Compute solutions through Nℓ = 2^ellMax + 1 
ELL = (params.kmin+3:ellMax)'; 

% Smoothing params
params.nu1 = 2;      % Number of pre-smoothing steps
params.nu2 = 2;      % Number of post-smoothing steps 
params.omega = 1;    % Relaxation parameter

% Function handle for smoother
S_fun = @SMOOTH_lineRB; 


% Number of MGCYC iterations
r = 3;               % for FMG
maxIter = ellMax+1; % for mg


% Define function 
u_fun = @(xx,yy) exp(xx.*yy) + xx/2; 
% u_fun = @(xx,yy) sin(xx).*sin(yy);
% u_fun = @(xx,yy) xx.*(1-xx).*yy.*(1-yy); 





%% Problem Setup
uCheb = chebfun2(u_fun, [0 1 0 1]);
Uxx = diff(uCheb,2,2);  % diff(f,n,dim), dim=1 for y, 2 for x
Uyy = diff(uCheb,2,1);
fCheb = -params.a*Uxx - params.b*Uyy;  

% Initialize error, residual norm and time storage for FMG
err_FMG = cell(1,length(ELL)); 
errNorm_FMG = zeros(length(ELL),1); 
residNorm_FMG = zeros(length(ELL),1); 
T_FMG = zeros(length(ELL),1);

% Initialize error, residual norm and time storage for mg
err_mg = cell(1, length(ELL)); 
errNorm_mg = zeros(length(ELL),1); 
residNorm_mg = zeros(length(ELL),1); 
T_mg = zeros(length(ELL),1); 





%% Solve for each ell in ELL

for l = 1:length(ELL)
    
    %%  =====  Problem setup for this ell  =====

    params.ell = ELL(l);  % Finest grid is Nell = 2^𝓁 + 1

    % Define finest domain and make Gamma & Omega masks
    Nel = 2^(params.ell)+1; 
    xel = linspace(0, 1, Nel);   
    yel = linspace(0, 1, Nel);
    [Xel, Yel] = ndgrid(xel, yel);
    Gamma = get_GammaMask(Nel);
    Omega = ~Gamma;
    
    % Define exact solution, UelGamma and Fel 
    Uexact = u_fun(Xel, Yel);
    UelGamma = Uexact;              UelGamma(Omega) = 0; 
    Fel = fCheb(Xel, Yel);          Fel(Gamma) = 0;


    %% =====  Solve with FMG and mg  =====
    
    % FMG
    tic;
    U_FMG = FMG(UelGamma, Fel, r, params, S_fun);
    err_FMG_Omega = Uexact(Omega) - U_FMG(Omega);
    T_FMG(l) = toc;

    % mg 
    tic;
    U_mg = MG(UelGamma, Fel, maxIter, params, S_fun);
    err_mg_Omega = Uexact(Omega) - U_mg(Omega);
    T_mg(l) = toc;
    

    %% =====  Record stuff  =====

    % FMG and mg estimated outputs
    hSq = (1/(Nel-1))^2;
    D = get_diffMat(Nel);
    LU_FMG = 1/hSq*(params.a*D*U_FMG + params.b*U_FMG*D);
    LU_mg  = 1/hSq*(params.a*D*U_mg + params.b*U_mg*D);

    % Record error and error norm on interior
    err_FMG(l) = {err_FMG_Omega};
    err_mg(l)  = {err_mg_Omega}; 
    errNorm_FMG(l) = norm(err_FMG_Omega, 'inf');
    errNorm_mg(l) = norm(err_mg_Omega, 'inf');

    % Record defect on interior  
    normF = norm(Fel(Omega), 'inf');
    residNorm_FMG(l) = norm(Fel(Omega) - LU_FMG(Omega), 'inf')/normF;
    residNorm_mg(l)  = norm(Fel(Omega) - LU_mg(Omega), 'inf')/normF;
end





%% Comparison table

NelVec = 2.^(ELL) + 1;
hVec = (1./(NelVec-1)); 

% Comput expected convergence factor
orderDMat = 2;
hFactor = 2;
convFactor = hFactor^orderDMat;

% Check whether next FMG error reduces by approx convFactor
ordCheck_FMG = nan(size(errNorm_FMG));
ordCheck_FMG(2:end) = errNorm_FMG(1:end-1) / convFactor; 
ordCheck_FMG_str = num2str(ordCheck_FMG, '%.2e');
ordCheck_FMG_str(1) = " ";

% Check whether next mg error reduces by approx convFactor
ordCheck_mg = nan(size(errNorm_mg));
ordCheck_mg(2:end) = errNorm_mg(1:end-1)/convFactor;
ordCheck_mg_str = num2str(ordCheck_mg, '%.2e'); 
ordCheck_mg_str(1) = ' ';

% Make some strings to control how table output looks 
Nel_str = num2str(NelVec);
hVec_str = num2str(hVec, '%.2e');  
err_FMG_str = num2str(errNorm_FMG, '%.2e');
err_mg_str = num2str(errNorm_mg, '%.2e');
T_FMG_str = num2str(T_FMG, '%.2e');    
T_mg_str = num2str(T_mg, '%.2e');  
res_FMG_str = num2str(residNorm_FMG, '%.2e');
res_mg_str = num2str(residNorm_mg, '%.2e');

% Make two different table lables 
names_wChecks = {'Nℓ','‖U-Ufmg‖','FMG Err /4','‖U-Umg‖','MG Err /4',...
            '   Nℓ ','‖F-LUfmg‖/‖F‖','‖F-LUmg‖/‖F‖'};
names_noChecks = {'Nℓ','‖U-Ufmg‖','‖U-Umg‖', ...
               '   Nℓ ','‖F-LUfmg‖/‖F‖','‖F-LUmg‖/‖F‖'};

% Make two different tables 
resultsTbl_wChecks = table(Nel_str, err_FMG_str, ordCheck_FMG_str, ...
                            err_mg_str,  ordCheck_mg_str, ...
                            Nel_str, ...
                            res_FMG_str, ...
                            res_mg_str, ...
                    'VariableNames',  names_wChecks);
resultsTbl_noChecks = table(Nel_str, err_FMG_str, err_mg_str, ...
                            Nel_str, res_FMG_str, res_mg_str, ...
                    'VariableNames',  names_noChecks);

% Print details of this run and display one table  
% fprintf('\n  U = %s     SMOOTHER: %s\n\n', func2str(u_fun), func2str(S_fun))
% Paramtbl = struct2table(params, 'AsArray', true);
% disp(Paramtbl)
% fprintf('\n')
fprintf('\n  SMOOTHER: %s\n\n', func2str(S_fun))
fprintf('\n')
fprintf('%sError Comparison %sResidual Comparison \n\n', ...
         repmat(' ', 4),    repmat(' ', 4))
disp(resultsTbl_noChecks) 
%}





%% Error Plotz
%{

numPlots = length(ELL);
numRows = 4;
numCols = ceil(numPlots/numRows);

figure(1); clf

for l = 1:length(ELL)
    ell = ELL(l);
    Nel = 2^ell+1; 
    xel = linspace(0, 1, Nel);   
    yel = linspace(0, 1, Nel);
    [Xel, Yel] = ndgrid(xel, yel);

    Omega = ~get_GammaMask(Nel);
    Err = zeros(Nel,Nel);
    Err(Omega) = err_FMG{l};

    subplot(numRows, numCols, l);
    surf(Xel, Yel, Err);
    title(sprintf('ell = %d, N = %d', ell, Nel))
end


%}