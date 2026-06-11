% kronSolve solves vectorized 1/h₀²L₀U₀(:) = RHS(:) and returns matrix U0
% IMPORTANT: Assumes RHS is not multiplied by h₀²

% INPUT
% F0        N₀ × N₀ with F values on interior and zeros on boundary
% params    struct with coeff of the PDE
% U0_Gamma  N₀ × N₀ with U values on boundary and zeros on interior

% OUTPUT
% U0        N₀ × N₀ with U values on boundary and interior

% DERIVATION
% Let
%   Uint  Nₖ×Nₖ with unknowns on interior and zeros on boundary
%   Ubc   Nₖ×Nₖ with zeros on interior and knowns on boundary
% Then
%   U = Uint + Ubc, so LU = F can be written as
%   a/h²*D*(Uint + Ubc) + b/h²*(Uint + Ubc)*D = F
%                   a/h²*D*Uint + b/h²*Uint*D = RHS,
% where
%   RHS := F - 1/h²*(a*D*Ubc + b*Ubc*D)

function U0 = kronSolve(F0, params, U0_Gamma)

% Calculate stuff based on inputs
N0 = size(F0, 1);
hSq = (1/(N0-1))^2;
n = N0-2;  % Number of interior nodes in one dimension

% Build n² × n² difference operator
e = ones(n,1);
A = spdiags([-params.a*e, 2*params.a*e, -params.a*e], [-1,0,1], n, n);
B = spdiags([-params.b*e, 2*params.b*e, -params.b*e], [-1,0,1], n, n);
L0_kron = kron(speye(n),A) + kron(B,speye(n));

if nargin < 3
    % Compute RHS on the interior
    RHSint = hSq*F0(2:end-1, 2:end-1);

    % Solve
    u0_int = L0_kron \ RHSint(:) ;     % Vectorized u interior
    U0_int = reshape(u0_int, n,  n);   % Put back into matrix form

    % Assign boundary and interior
    U0 = zeros(N0, N0);
    U0(2:end-1, 2:end-1) = U0_int;

else
    % Build BC
    D = get_diffMat(N0);
    BC = 1/hSq*(params.a*D*U0_Gamma + params.b*U0_Gamma*D);

    % Compute RHS on the interior
    RHSint = F0(2:end-1, 2:end-1) - BC(2:end-1, 2:end-1);

    % Solve
    u0_int = L0_kron \ RHSint(:) ;     % Vectorized u interior
    U0_int = reshape(u0_int, n,  n);   % Put back into matrix form

    % Assign boundary and interior
    U0 = U0_Gamma;
    U0(2:end-1, 2:end-1) = U0_int;
end


end