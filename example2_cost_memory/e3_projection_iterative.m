function [mode,timing] = e3_projection_iterative(N,cfg,anchor)
% Ordinary low-spectrum eigs: forward action only, without shift-invert.
clockTotal=tic; clockSetup=tic;
n=(-N:N-1)'; Q=2*N;
[n1,n2]=ndgrid(n,n); indices=[n1(:),n2(:)];
y=2*pi*(0:Q-1)'/Q;
E=cfg.base1D.parent(y,y');
if cfg.dimension==1
    k=cfg.k(:); qx=(indices+k.')*cfg.p(:);
    qy=[]; K=qx.^2; sqrtE=sqrt(E); shape=[Q,Q];
else
    k=cfg.k4(:);
    a=(indices+k(1:2).')*cfg.p(:);
    b=(indices+k(3:4).')*cfg.p(:);
    qx=cfg.R(1,1)*a+cfg.R(2,1)*b.';
    qy=cfg.R(1,2)*a+cfg.R(2,2)*b.';
    K=qx.^2+qy.^2;
    sqrtE=sqrt(reshape(E,Q,Q,1,1)+reshape(E,1,1,Q,Q));
    shape=[Q,Q,Q,Q];
end
seed=anchor.seed(:); Mseed=mass_power(seed,1);
seedMass=real(seed'*Mseed);
opts=struct('issym',true,'isreal',false,'tol',cfg.eigsTolerance, ...
    'maxit',cfg.eigsMaxIterations);
count=cfg.eigsCounts(cfg.Ngrid==N);
timing.Setup=toc(clockSetup); clockSolve=tic;
for attempt=1:3
    [Z,D,flag]=eigs(@forward_operator,numel(K),count,'smallestreal',opts);
    values=real(diag(D));
    V=zeros(size(Z),'like',Z);
    for col=1:size(Z,2), V(:,col)=mass_power(Z(:,col),-.5); end
    scores=abs(V'*Mseed).^2/seedMass;
    scores(~isfinite(values))=0;
    [~,best]=max(scores);
    cluster=abs(values-values(best))<=cfg.clusterTolerance;
    c=V(:,cluster)*(V(:,cluster)'*Mseed);
    Mc=mass_power(c,1); c=c/sqrt(real(c'*Mc));
    Mc=mass_power(c,1);
    tracking=abs(c'*Mseed)^2/(real(c'*Mc)*seedMass);
    if tracking>=cfg.trackingTolerance, break; end
    count=min(2*count,numel(K)-2);
end
timing.Solve=toc(clockSolve); clockSelect=tic;
lambda=real(c'*(K(:).*c))/real(c'*Mc);
residual=norm(K(:).*c-lambda*Mc)/(norm(K(:).*c)+abs(lambda)*norm(Mc));
mode=struct('N',N,'n',n,'k',k,'c',c,'lambda',lambda, ...
    'algebraicResidual',residual,'trackingScore',tracking, ...
    'selectionCandidates',count,'selectionScoreGap',NaN,'clusterSize',nnz(cluster), ...
    'solverFlag',flag);
if cfg.dimension==2
    mode.C=reshape(c,numel(a),numel(b));
    mode.a=a; mode.b=b; mode.qx=qx; mode.qy=qy; mode.nu2=K;
end
timing.Select=toc(clockSelect); timing.Total=toc(clockTotal);

    function z=mass_power(x,power)
        C=reshape(x,shape);
        z=fftshift(fftn(sqrtE.^(2*power).*ifftn(ifftshift(C))));
        z=z(:);
    end
    function z=forward_operator(x)
        z=mass_power(K(:).*mass_power(x,-.5),-.5);
    end
end
