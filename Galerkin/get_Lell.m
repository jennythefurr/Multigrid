% get_Lell returns L such that 1/h²Lu = f is a finite diff approx of 
%               -∇⋅(a ∇u) = f with Dirichlet BC
% where a(x,y) and u(x,y) are such that, if a(x,y) is discontinuous, 
%   - discontinuity/ies do not occur on a grid line 
%   - a ∇u is continuous
%   - jump condition/conservation of flux is satisfied 

%    INPUT 
% a_fh      Function handle for coefficient a(x,y)
% Nell      Size the finest grid in one dimension, including boundary

%    OUTPUT
% Lell      Nell² x Nell² sparse difference operator 

function Lell = get_Lell(a_fh, Nell)

% Define stuff based on input
n = Nell-2; 
Nsq = Nell*Nell;
hSq = (1/(Nell-1))^2;

% Make matrix of a values on the full domain
x = linspace(0, 1, Nell);   Nx = length(x);
y = linspace(0, 1, Nell);   Ny = length(y);
[X, Y] = ndgrid(x, y);
aMat = a_fh(X, Y); 

% Ind vectors and central values of aMat 
ii = 2:Ny-1;        jj = 2:Nx-1;
aij = aMat(ii, jj);

% Make n x n coeff matrices
SL = (-2*aMat(ii-1, jj).*aij) ./ (aMat(ii-1, jj) + aij); % col to left
SA = (-2*aMat(ii, jj+1).*aij) ./ (aMat(ii, jj+1) + aij); % row above
SB = (-2*aMat(ii, jj-1).*aij) ./ (aMat(ii, jj-1) + aij); % row below 
SR = (-2*aMat(ii+1, jj).*aij) ./ (aMat(ii+1, jj) + aij); % col to right
SC = -(SL + SA + SB + SR);

%% Add zeros/ones to boarder to make Nell x Nell coeff matrices 
zeroCol = zeros(n,1);
zeroRow = zeros(1,Nell);

% Move first col of zeros to end for spdiags
SL = [zeroRow;
       SL, zeroCol, zeroCol;
       zeroRow];
% Move first row of zeros to bottom for spdiags
SA = [zeroCol, SA, zeroCol;
       zeroRow;
       zeroRow];
% Main diagonal stays the same 
SC = [ones(1,Nell);
       ones(n,1), SC, ones(n,1);
       ones(1,Nell)];
% Move last row of zeros to top for spdiags
SB = [zeroRow;
       zeroRow;
       zeroCol, SB, zeroCol];
% Move last col of zeros to front for spdiags
SR = [zeroRow;
       zeroCol, zeroCol, SR;
       zeroRow];

% Make unscaled Lell
Lell = spdiags([SL(:), SA(:), SC(:), SB(:), SR(:)], [-Nell, -1, 0, 1, Nell], Nsq, Nsq);

% Scale interior with 1/h²
Omega = ~get_GammaMask(Nell);
Lell(Omega,:) = 1/hSq*Lell(Omega,:);
end