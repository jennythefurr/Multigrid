% SMOOTH_lineRB does one step of GS-RB line-wise smoothing on U
%
% U         Nₖ×Nₖ matrix of the values to be smoothed
% F         Nₖ×Nₖ matrix of outputs such that 1/h²*LₖU ≈ F
% params    struct with coeff of the PDE and the smoothing parameter

function U = SMOOTH_lineRB(U, F, params)

% Define stuff based on inputs
Nk = size(U,1); 
hkSq = (1/(Nk-1))^2;

% Some extra stuff
n = Nk-2;      % number of interior points
e = ones(n,1); 

if abs(params.a) > abs(params.b) % Indicates stronger coupling in x

    % Solve one column at a time
    % Write system with j constant terms on left:
    % −aU(ii-1,j)+cU(ii,j)−aU(ii+1,j) = h²F(ii,j)+bU(ii,j-1)+bU(ii,j+1)

    ii = 2:Nk-1;        
    jEven = 2:2:Nk-1;   % Even col inds
    jOdd = 3:2:Nk-1;    % Odd col inds
    L_line = spdiags([-params.a*e, params.c*e, -params.a*e], -1:1, n, n);

    if params.omega == 1
        % RHS = h²F(ii,j) + bU(ii,j-1) + bU(ii,j+1) + BV

        % Red lines
        RHS = hkSq*F(ii,jEven) + params.b*U(ii,jEven-1) + params.b*U(ii,jEven+1);
        RHS(1,:) = RHS(1,:) + params.a*U(1, jEven);
        RHS(end,:) = RHS(end,:) + params.a*U(end, jEven);
        U(ii,jEven) = L_line\RHS;

        % Black lines
        RHS = hkSq*F(ii,jOdd) + params.b*U(ii,jOdd-1) + params.b*U(ii,jOdd+1);
        RHS(1,:) = RHS(1,:) + params.a*U(1, jOdd);
        RHS(end,:) = RHS(end,:) + params.a*U(end, jOdd);
        U(ii,jOdd) = L_line\RHS; 

    else
        % Red lines
        RHS = hkSq*F(ii,jEven) + params.b*U(ii,jEven-1) + params.b*U(ii,jEven+1);
        RHS(1,:) = RHS(1,:) + params.a*U(1, jEven);
        RHS(end,:) = RHS(end,:) + params.a*U(end, jEven);
        Z = L_line\RHS;
        U(ii,jEven) = U(ii,jEven) + params.omega*(Z - U(ii,jEven));

        % Black lines
        RHS = hkSq*F(ii,jOdd) + params.b*U(ii,jOdd-1) + params.b*U(ii,jOdd+1);
        RHS(1,:) = RHS(1,:) + params.a*U(1, jOdd);
        RHS(end,:) = RHS(end,:) + params.a*U(end, jOdd);
        Z = L_line\RHS;
        U(ii,jOdd) = U(ii,jOdd) + params.omega*(Z - U(ii,jOdd)); 
    end

else % abs(a) < abs(b) Indicates stronger coupling in y direction

    % Solve one row at a time
    % Write system with i constant terms on the left:
    % −bU(i,jj-1)+cU(i,jj)−bU(i,jj+1) = h²F(i,jj)'+aU(i-1,jj)'+aU(i+1,jj)'

    % Transpose rows to cols, compute, then transpose back to rows

    jj = 2:Nk-1;        
    iEven = 2:2:Nk-1;   % Even row inds
    iOdd = 3:2:Nk-1;    % Odd row inds
    L_line = spdiags([-params.b*e, params.c*e, -params.b*e], -1:1, n, n);

    if params.omega == 1
        % Red Lines
        RHS = hkSq*F(iEven,jj)' + params.a*U(iEven-1,jj)' + params.a*U(iEven+1,jj)';
        RHS(1,:) = RHS(1,:) + params.b*U(iEven, 1)';
        RHS(end,:) = RHS(end,:) + params.b*U(iEven, end)';
        U(iEven,jj) = (L_line\RHS)'; 

        % Black Lines
        RHS = hkSq*F(iOdd,jj)' + params.a*U(iOdd-1,jj)' + params.a*U(iOdd+1,jj)';
        RHS(1,:) = RHS(1,:) + params.b*U(iOdd, 1)';
        RHS(end,:) = RHS(end,:) + params.b*U(iOdd, end)';
        U(iOdd,jj) = (L_line\RHS)';  
    else
        % Red Lines
        RHS = hkSq*F(iEven,jj)' + params.a*U(iEven-1,jj)' + params.a*U(iEven+1,jj)';
        RHS(1,:) = RHS(1,:) + params.b*U(iEven, 1)';
        RHS(end,:) = RHS(end,:) + params.b*U(iEven, end)';
        Z = (L_line\RHS)'; 
        U(iEven,jj) = U(iEven,jj) + params.omega*(Z - U(iEven,jj));

        % Black Lines
        RHS = hkSq*F(iOdd,jj)' + params.a*U(iOdd-1,jj)' + params.a*U(iOdd+1,jj)';
        RHS(1,:) = RHS(1,:) + params.b*U(iOdd, 1)';
        RHS(end,:) = RHS(end,:) + params.b*U(iOdd, end)';
        Z = (L_line\RHS)'; 
        U(iOdd,jj) = U(iOdd,jj) + params.omega*(Z - U(iOdd,jj)); 
    end
end

end