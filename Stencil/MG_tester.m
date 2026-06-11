clear; clc

%% Stuff to fiddle with

% Problem params
params.a = 1;        % a is coeff of -u(i±1, j)
params.b = 1;        % b is coeff of -u(i, j±1) 
params.c = 2*(params.a+params.b);  % c is coeff of  u(i, j) 

% MG params
params.kmin = 2;     % Coarsest grid is N₀ = 2^kmin+1
params.gamma = 1;    % Cycle index for the multigrid cycle

% Smoothing params
params.nu1 = 1;      % Number of pre-smoothing steps
params.nu2 = 1;      % Number of post-smoothing steps 
params.omega = 1;    % Relaxation parameter

% Function handle for smoother
S_fun = @SMOOTH_lineRB; 

% Make a vector of ell values 
lMax = 10;    
ELL = ((params.kmin+1):lMax)';    

% Number of times to iterate multigrid
maxIter = lMax+1;

% Define function 
u_fun = @(xx,yy) exp(xx.*yy) + xx/2; 
% u_fun = @(xx,yy) sin(xx).*sin(yy);
% u_fun = @(xx,yy) xx.*(1-xx).*yy.*(1-yy); 


%% Problem Setup
uCheb = chebfun2(u_fun, [0 1 0 1]);
Uxx = diff(uCheb,2,1);
Uyy = diff(uCheb,2,2);
fCheb = -params.a*Uxx - params.b*Uyy;  

% Initialize norm vectors and stuff
errNormGamma = zeros(length(ELL),1);
errNorm = zeros(length(ELL),1); 
residNorm = zeros(length(ELL),1); 
T = zeros(length(ELL),1);


%% Loop over different ell values
for l = 1:length(ELL)

    % Define Ωh𝓁 + 𝚪h𝓁 for this ell
    params.ell = ELL(l);  % Finest grid is Nell = 2^𝓁 + 1
    tic;
    Nel = 2^(params.ell)+1; 
    xel = linspace(0, 1, Nel);   
    yel = linspace(0, 1, Nel);
    [Xel, Yel] = ndgrid(xel, yel);
    Gamma = get_GammaMask(Nel);
    Omega = ~Gamma;

    % Create Nℓ x Nℓ matrix of outputs on Ωhℓ
    Fel = zeros(Nel, Nel); 
    Fel(Omega) = fCheb(Xel(Omega), Yel(Omega));

    % Create Nℓ x Nℓ matrix of boundary values on 𝚪hℓ
    UelGamma = zeros(Nel, Nel);
    UelGamma(Gamma) = u_fun(Xel(Gamma), Yel(Gamma)); 

    % MG for this ell 
    Umg = MG(UelGamma, Fel, maxIter, params, S_fun);
    T(l) = toc;


    %% =====  MG test stuff  =====

    % Exact solution on Nℓ x Nℓ
    hSq = (1/(Nel-1))^2;
    Uexact = u_fun(Xel, Yel);

    % MG estimated output
    D = get_diffMat(Nel);
    LUmg = 1/hSq*(params.a*D*Umg + params.b*Umg*D);

    % Record error on boundary and interior  
    errNormGamma(l) = norm(Uexact(Gamma) - Umg(Gamma), 'inf'); 
    errNorm(l) = norm(Uexact(Omega) - Umg(Omega), 'inf');

    % Record defect on interior  
    residNorm(l) = norm(Fel(Omega) - LUmg(Omega), 'inf'); 
end


%% Print out norms and times and stuff
%
stencilOrder = 2;
hFactor = 2;
convFactor = hFactor^stencilOrder;


NelVec = 2.^(ELL) + 1;
hVec = (1./(NelVec-1)); 

ordCheck = zeros(size(errNorm));
ordCheck(2:end) = errNorm(1:end-1)/convFactor;

Nel_str = num2str(NelVec);
hVec_str = num2str(hVec, '%.2e'); 
T_str = num2str(T, '%.2e'); 
err_str = num2str(errNorm, '%.3e');
oCh_str = num2str(ordCheck, '%.3e');  
res_str = num2str(residNorm, '%.3e');

varNames = {'Nℓ','hℓ','Time Taken','‖U-Umg‖', 'Conv Check','‖F-1/h²LUmg‖'};

ResultsTbl = table(Nel_str, hVec_str, T_str, err_str, oCh_str, res_str, ...
                    'VariableNames',  varNames);

fprintf('   Vanilla Multigrid results: \n\n')
disp(ResultsTbl) 

%}




%% Error Plot
%{
% Compute h values
hVec = 1./(2.^(ELL+p));

figure(1); clf
loglog(hVec, errNormOmega, 'o-','LineWidth',1.5);
xlabel('$h_\ell$', 'FontSize', 15,'Interpreter','latex');
ylabel(['$\Vert\, \mathrm{U}-\mathrm{U}_{\mathrm{fmg}}\Vert \ $ ' ...
    '    on $\ \Omega$'], 'FontSize', 12,'Interpreter','latex');
title('Error after FMG vs final mesh width ($N_0 = 5$)',...
    'FontSize', 14,'Interpreter','latex');

pfit_err = polyfit(log(hVec), log(errNormOmega), 1);
slopeErr = pfit_err(1);

fprintf('\n\n')
fprintf('Slope of log(h) vs log(err): %.4f\n', slopeErr);
%}



%% Defect Plot
%{
figure(2); clf
loglog(hVec, defNormOmega, 'o-','LineWidth',1.5);
xlabel('$h_\ell$', 'FontSize', 15,'Interpreter','latex');
ylabel(['$\Vert \, \mathrm{F} \, - \ h^{-2} \mathrm{L} \,' ...
    '    \mathrm{U}_{\mathrm{fmg}} \Vert \ $  on $\ \Omega$'],...
    'FontSize', 12,'Interpreter','latex');
title('Relative defect after FMG vs final mesh width ($N_0 = 5$)',...
    'FontSize', 14,'Interpreter','latex');

pfit_def = polyfit(log(hVec), log(defNormOmega), 1);
slopeDef = pfit_def(1);

fprintf('Slope of log(h) vs log(defect): %.4f\n', slopeDef);
%}



%% Performance Measure-er
%{
profile on
U = FMG(p, ell , gamma, nu1, nu2, r, LStencil, Fel, Uel_Gamma, omega);
profile viewer
%}


%% Plotz

%{
minZ = min(Uexact(:));
maxZ = max(Uexact(:));

figure(3); clf 
surf(Xel, Yel, Uexact, 'EdgeColor', 'none')
zlim([minZ maxZ])

figure(4); clf 
surf(Xel, Yel, Ufmg, 'EdgeColor', 'none')
zlim([minZ maxZ])

figure(5); clf 
surf(Xel, Yel, Uexact-Ufmg, 'EdgeColor', 'none')
%}