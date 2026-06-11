% SMOOTH_lineLEX does one step of GS-LEX line-wise smoothing on U
%
% U         Nₖ×Nₖ matrix of the values to be smoothed
% F         Nₖ×Nₖ matrix of outputs such that 1/h²*LₖU ≈ F
% params    struct with coeff of the PDE and the smoothing parameter

function U = SMOOTH_lineLEX(U, F, params)

% Define stuff based on inputs
Nk = size(U,1); 
hkSq = (1/(Nk-1))^2; 

% Some extra stuff
n = Nk-2;      % number of interior points
e = ones(n,1); 

if abs(params.a) > abs(params.b) % Indicates stronger coupling in x 

% Solve one column at a time. 
% Write the system with j terms on left: 
% −aU(ii-1,j) + cU(ii,j) − aU(ii+1,j) = h²F(ii,j) + bU(ii,j-1) + bU(ii,j+1)

    ii = 2:Nk-1; 
    L_line = spdiags([-params.a*e, params.c*e, -params.a*e], -1:1, n, n);

    if params.omega == 1 
        for j = 2:Nk-1

            % RHS = h²F(ii,j) + bU(ii,j-1) + bU(ii,j+1) + BV
            RHS = hkSq*F(ii,j) + params.b*U(ii,j-1) + params.b*U(ii,j+1);
            RHS(1) = RHS(1) + params.a*U(1, j); 
            RHS(end) = RHS(end) + params.a*U(end, j);
            
            % Solve for interior LHS column
            U(ii,j) = L_line\RHS;
        end

    else
        for j = 2:Nk-1
            RHS = hkSq*F(ii,j) + params.b*U(ii,j-1) + params.b*U(ii,j+1);
            RHS(1) = RHS(1) + params.a*U(1, j); 
            RHS(end) = RHS(end) + params.a*U(end, j);
            Z = L_line\RHS;
            U(ii,j) = U(ii,j) + params.omega*(Z - U(ii,j));
        end
    end

else % abs(a) < abs(b) Indicates stronger coupling in y direction

% Solve one row at a time. 
% Write the system with i constant terms on the left:
% −bU(i,jj-1)+cU(i,jj)−bU(i,jj+1) = h²F(i,jj)' + aU(i-1,jj)' + aU(i+1,jj)'

% Transpose rows to cols, compute, transpose back to rows

    jj = 2:Nk-1; 
    L_line = spdiags([-params.b*e, params.c*e, -params.b*e], -1:1, n, n); 

    if params.omega == 1
        for i = 2:Nk-1

            % RHS = h²F(i,jj) + aU(i-1,jj) + aU(i+1,jj) + BV
            RHS = hkSq*F(i,jj)' + params.a*U(i-1,jj)' + params.a*U(i+1,jj)';  
            RHS(1) = RHS(1) + params.b*U(i, 1);
            RHS(end) = RHS(end) + params.b*U(i, end);
            
            % Solve for interior LHS row
            U(i,jj) = (L_line\RHS)';
        end

    else
        for i = 2:Nk-1
            RHS = hkSq*F(i,jj)' + params.a*U(i-1,jj)' + params.a*U(i+1,jj)';  
            RHS(1) = RHS(1) + params.b*U(i, 1);
            RHS(end) = RHS(end) + params.b*U(i, end);
            Z = (L_line\RHS)';
            U(i,jj) = U(i,jj) + params.omega*(Z - U(i,jj));
        end

    end
end

end