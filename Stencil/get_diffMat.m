% D is an Nₖ × Nₖ sparse difference operator 
%
% D can be used to approximate -aUxx - bUyy = F like so:
% Lₕ[U] = 1/h²*a*D*U + 1/h²*b*U*D 

function D = get_diffMat(Nk)
    e = ones(Nk,1);
    D = spdiags([-e, 2*e, -e], [-1, 0, 1], Nk, Nk); 
end 