function mode = qp2_select(out,seed,cfg)
% Select by mass overlap and project the seed onto any degenerate cluster.
seed = seed(:);
Mseed = out.M*seed;
seedMass = real(seed'*Mseed);
scores = abs(out.V'*Mseed).^2/seedMass;
[~,best] = max(scores);
distance = abs(out.lambda-out.lambda(best));
cluster = distance<=cfg.clusterTolerance*max(1,abs(out.lambda(best)));
V = out.V(:,cluster);
c = V*(V'*Mseed);
Mc = out.M*c;
normalization = sqrt(real(c'*Mc));
c = c/normalization;
Mc = Mc/normalization;
Kc = out.K.*c;
lambda = real(c'*Kc)/real(c'*Mc);
algebraicResidual = norm(Kc-lambda*Mc) ...
    /(norm(Kc)+abs(lambda)*norm(Mc));
trackingScore = abs(c'*Mseed)^2/(real(c'*Mc)*seedMass);

[n1,n2] = ndgrid(out.n,out.n);
pairIndices = [n1(:),n2(:)];
a = (pairIndices+out.k(1:2)')*cfg.p(:);
b = (pairIndices+out.k(3:4)')*cfg.p(:);
qx = cfg.R(1,1)*a+cfg.R(2,1)*b';
qy = cfg.R(1,2)*a+cfg.R(2,2)*b';
pairSize = numel(out.n)^2;
mode = struct('N',out.N,'n',out.n,'k',out.k,'c',c,'lambda',lambda, ...
    'algebraicResidual',algebraicResidual,'trackingScore',trackingScore, ...
    'clusterSize',nnz(cluster),'C',reshape(c,pairSize,pairSize), ...
    'a',a,'b',b,'qx',qx,'qy',qy,'nu2',qx.^2+qy.^2);
end
