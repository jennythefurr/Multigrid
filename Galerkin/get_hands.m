%   INPUT
% isJumpingCoeff    True for jumping coefficient problem, false for a regular one
%
%   OUTPUT
% a_fh      function handle for coefficient function 
% u_fh      function handle for true solution function 
% f_fh      function handle for PDE output function 

function [a_fh, u_fh, f_fh] = get_hands(isJumpingCoeff)

if isJumpingCoeff
    % Discontinuous coefficients
    d = 0.57;      aL = 1;     aR = 10;
    a_fh = @(xx,yy) aL*(xx <= d) + aR*(xx > d);

    % Problem functions
    u_fh = @(xx,yy) sin(yy).*(xx-d).^2;
    f_fh = @(xx,yy) a_fh(xx,yy).*sin(yy).*((xx-d).^2 - 2);
else
    % Continuous coefficients
    a_fh = @(X,Y) ones(size(X));
    aCheb = chebfun2(a_fh, [0 1 0 1]);

    % True solution
    u_fh = @(X,Y) exp(X.*Y) + X/2;
    uCheb = chebfun2(u_fh, [0 1 0 1]);

    % Define F from coefficients and true solution
    Uxx = diff(uCheb,2,2);  % diff(f,n,dim), dim=2 for x
    Uyy = diff(uCheb,2,1);  % diff(f,n,dim), dim=1 for y
    fCheb = -aCheb.*(Uxx + Uyy); 
    f_fh = @(X,Y) fCheb(X,Y);
end
end