% get_GammaMask returns Nk × Nk mask with false on interior and true on boundary 
% vector = U(Gamma) returns a vector of boundary values
% M(Gamma) = 0 sets boundary of M to zero and does not change dimensions

function Gamma = get_GammaMask(Nk)

Gamma = false(Nk, Nk);
Gamma(1,:) = true;   Gamma(:,1) = true; 
Gamma(end,:) = true; Gamma(:,end) = true;

end