%    INPUT 
% Nk   Number of points per one direction, fine grid
%
%    OUTPUT
% interp2D Nk² × Nkm1² sparse bilinear interpolation operator

function interp2D = get_Interp(Nk)

%% Step 1: Make 1D FW Restriction operator 

% Define stuff based on inputs 
Nkm1 = (Nk+1)/2;    % Number of points per direction, coarse grid

ii = (2:Nkm1-1)';   % Rows with coefficients
jj = (2:2:Nk-3)';   % Columns where first coeff appears 
e = ones(size(ii));

rowInds = [ii; ii; ii];     % Rows to put the three coeffs on 
colInds = [jj; jj+1; jj+2]; % Columns to put the three coeffs on 
coeffs = [e; 2*e; e];       % FW restrict coeffs are 1 2 1

% Build a 1D FW Restriction operator that leaves boundary rows unchanged
restrict1D = 1/4*sparse(rowInds, colInds, coeffs, Nkm1, Nk);

%% Step 2: Make 2D Bilinear Interpolation operator with zeros on boundary rows

% Make interp1D 
interp1D = 2*restrict1D';    % most of interp1D is multiple of restrict1D
interp1D(2,1) = 1/2;         % Fix second row
interp1D(end-1,end) = 1/2;   % Fix second to last row 

% 2D Bilinear Interpolation operator is tensor product of two interp1D
interp2D = kron(interp1D, interp1D); 

%% Step 3: Handle boundary rows

% Inds of coarse grid boundary 
coarseBoundRows = get_GammaMask(Nkm1);

% Compute indices where fine grid boundary coincides with coarse grid boundary
[I,J] = ndgrid(1:Nk, 1:Nk);
fineBoundRows_shared = get_GammaMask(Nk) & ...
                       mod(I-1,2)==0 & ...
                       mod(J-1,2)==0;

% Make Nkm1^2 identity to steal from 
I = speye( Nkm1 * Nkm1 );

% Assign identity rows to boundary rows
interp2D(fineBoundRows_shared,:) = I(coarseBoundRows, :);
end