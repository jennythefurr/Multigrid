% SMOOTH_pointLEX_Galerk does one step of GSLEX point-wise smoothing on U
% 
% Lk        Nₖ²×Nₖ² difference operator
% uk        Nₖ²×1 vector of values to be smoothed
% fk        Nₖ²×1 vector of outputs such that Lₖuₖ ≈ fₖ
% omega     Smoothing parameter

function uBar = SMOOTH_pointLEX_Galerk(Lk, uk, fk, omega)

% Split Lk  
E = -tril(Lk, -1);
D = spdiags(diag(Lk), 0, size(Lk,1), size(Lk,2));
F = -triu(Lk, 1);

if omega == 1
    uBar = (D-E) \ (F*uk + fk);
else
      zk = (D-E) \ (F*uk + fk);
    uBar = uk + omega*(zk - uk);
end
end