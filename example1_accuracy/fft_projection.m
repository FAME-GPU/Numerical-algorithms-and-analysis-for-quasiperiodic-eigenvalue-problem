function out = fft_projection(N,k,Q,cfg)
% Retained modes are unchanged when the material sampling grid Q changes.
n = (-N:N-1)';
[n1,n2] = ndgrid(n,n);
nu = cfg.p(1)*(n1(:)+k(1))+cfg.p(2)*(n2(:)+k(2));
M = sampled_mass(n,Q,cfg);
K = diag(nu.^2);
[V,D] = eig(K,M,'chol');
[lambda,order] = sort(real(diag(D)));
V = V(:,order);
V = V./vecnorm(V);
residual = vecnorm(K*V-(M*V).*lambda') ...
    ./(vecnorm(K*V)+abs(lambda').*vecnorm(M*V));

v = cos(sqrt(2)*(1:numel(n1))')+1i*sin(sqrt(3)*(1:numel(n1))');
y = 2*pi*(0:Q-1)'/Q;
epsilon = cfg.parent(y,y');
C = complex(zeros(Q));
pos = mod(n,Q)+1;
C(pos,pos) = reshape(v,2*N,2*N);
product = fft2(epsilon.*ifft2(C));
product = product(pos,pos);
fftCheck = norm(M*v-product(:))/norm(product(:));

Mcheck = sampled_mass(n,2*Q,cfg);
out = struct('N',N,'n',n,'k',k,'M',M,'vectors',V, ...
    'lambda',lambda,'residual',residual', ...
    'fftCheck',fftCheck,'massGridChange',norm(M-Mcheck,'fro')/norm(Mcheck,'fro'));
end

function M = sampled_mass(n,Q,cfg)
y = 2*pi*(0:Q-1)'/Q;
epsilon = cfg.parent(y,y');
coefficients = fft2(epsilon)/Q^2;
[n1,n2] = ndgrid(n,n);
i = mod(n1(:)-n1(:)',Q)+1;
j = mod(n2(:)-n2(:)',Q)+1;
M = coefficients(sub2ind([Q,Q],i,j));
M = (M+M')/2;
end
