function [V,lambda,residual] = e4_solve(material,waveNumbers,bands)
% Original FFT mass action and inverse generalized eigenvalue problem.
count = size(waveNumbers,1);
shape = size(material);
mass = @(v) reshape(fftn(material.*ifftn(reshape(v,shape))),[],1);
diagonal = sum(waveNumbers.^2,2);
K = spdiags(diagonal,0,count,count);
opts.issym = true;
opts.isreal = false;
opts.spdB = true;
zero = find(diagonal==0);
if isempty(zero)
    [V,inverseValues,flag] = eigs(mass,count,K,bands,'largestreal',opts);
    lambda = real(1./diag(inverseValues));
else
    % Exact Gamma zero mode; Schur complement removes it from positive bands.
    active = find(diagonal>0);
    constant = zeros(count,1);
    constant(zero) = 1;
    column = mass(constant);
    M00 = real(column(zero));
    reduced = @(v) reduced_mass(v,mass,active,column,M00,count);
    Kr = spdiags(diagonal(active),0,numel(active),numel(active));
    [W,inverseValues,flag] = eigs(reduced,numel(active),Kr, ...
        bands-1,'largestreal',opts);
    V = complex(zeros(count,bands));
    V(zero,1) = 1;
    V(active,2:end) = W;
    V(zero,2:end) = -(column(active)'*W)/M00;
    lambda = [0;real(1./diag(inverseValues))];
end
assert(flag==0,'The band eigensolver did not converge.');
[lambda,order] = sort(lambda);
V = V(:,order);
V = V./vecnorm(V);
MV = zeros(size(V),'like',V);
for j=1:bands, MV(:,j)=mass(V(:,j)); end
KV = diagonal.*V;
scale = vecnorm(KV)+vecnorm(MV).*abs(lambda.');
residual = vecnorm(KV-MV.*lambda.')./max(scale,realmin);
end

function value = reduced_mass(v,mass,active,column,M00,count)
full = complex(zeros(count,1));
full(active) = v;
value = mass(full);
value = value(active)-column(active)*(column(active)'*v/M00);
end
