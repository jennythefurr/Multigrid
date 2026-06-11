%    INPUT 
% Nk   Number of points per one direction, fine grid
%
%    OUTPUT
% restrict2D Nkm1² × Nk² sparse full weight restriction operator

function restrict2D = get_Restrict(Nk)

%% Step 1: Make 2D FW Restriction operator with zeros on boundary rows

% Define stuff based on inputs 
Nkm1 = (Nk+1)/2;    % Number of points per direction, coarse grid

ii = (2:Nkm1-1)';     % Rows with coefficients
jj = (2:2:Nk-3)';     % Columns where first coeff appears 
e = ones(size(ii));

rowInds = [ii; ii; ii];     % Rows to put the three coeffs on 
colInds = [jj; jj+1; jj+2]; % Columns to put the three coeffs on 
coeffs = [e; 2*e; e];       % FW restrict coeffs are 1 2 1

% Build a 1D FW Restriction operator that leaves boundary rows unchanged
restrict1D = 1/4*sparse(rowInds, colInds, coeffs, Nkm1, Nk);

% 2D FW Restriction operator is tensor product of two restrict1D
restrict2D = kron(restrict1D, restrict1D); 


%% Step 2: Handle boundary rows

% Inds of coarse grid boundary 
coarseBoundRows = get_GammaMask(Nkm1);

% Compute indices where fine grid boundary coincides with coarse grid boundary
[I,J] = ndgrid(1:Nk, 1:Nk);
fineBoundRows_shared = get_GammaMask(Nk) & ...
                       mod(I-1,2)==0 & ...
                       mod(J-1,2)==0;

% Make Nk^2 identity to steal from 
I = speye( Nk * Nk);

% Assign identity rows to boundary rows
restrict2D(coarseBoundRows,:) = I(fineBoundRows_shared,:);
end