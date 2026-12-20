function out = qp2_projection(N,k4,Q,cfg)
% Full four-dimensional projection with an FFT-sampled mass matrix.
n = (-N:N-1)';
[n1,n2,n3,n4] = ndgrid(n,n,n,n);
indices = [n1(:),n2(:),n3(:),n4(:)];
k4 = k4(:);
waveNumbers = (indices+k4')*cfg.P;
K = sum(abs(waveNumbers).^2,2);
[M,epsilon] = sampled_mass(indices,Q,cfg);
[V,D] = eig(diag(K),M,'chol');
[lambda,order] = sort(real(diag(D)));
V = V(:,order);                    % Keep the M-orthonormal eigenvectors.
KV = K.*V;
MV = M*V;
residual = vecnorm(KV-MV.*lambda') ...
    ./(vecnorm(KV)+abs(lambda').*vecnorm(MV));

v = cos(sqrt(2)*(1:numel(K))')+1i*sin(sqrt(3)*(1:numel(K))');
C = complex(zeros(Q,Q,Q,Q));
pos = mod(n,Q)+1;
C(pos,pos,pos,pos) = reshape(v,2*N,2*N,2*N,2*N);
product = fftn(epsilon.*ifftn(C));
product = product(pos,pos,pos,pos);
fftCheck = norm(M*v-product(:))/norm(product(:));
Mcheck = sampled_mass(indices,2*Q,cfg);
massGridChange = norm(M-Mcheck,'fro')/norm(Mcheck,'fro');

out = struct('N',N,'n',n,'k',k4,'Q',Q,'indices',indices, ...
    'K',K,'M',M,'V',V,'lambda',lambda,'residual',residual', ...
    'fftCheck',fftCheck,'massGridChange',massGridChange);
end

function [M,epsilon] = sampled_mass(indices,Q,cfg)
y = 2*pi*(0:Q-1)'/Q;
pair = cfg.pairParent(y,y');
epsilon = reshape(pair,Q,Q,1,1)+reshape(pair,1,1,Q,Q);
coefficients = fftn(epsilon)/Q^4;
lookup = ones(size(indices,1));
stride = 1;
for d = 1:4
    lookup = lookup+stride*mod(indices(:,d)-indices(:,d)',Q);
    stride = stride*Q;
end
M = coefficients(lookup);
M = (M+M')/2;
end
