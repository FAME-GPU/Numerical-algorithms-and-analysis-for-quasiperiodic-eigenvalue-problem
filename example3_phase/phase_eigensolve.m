function modes=phase_eigensolve(dimension,N,k,phi,anchors,cfg)
% Original Q=2N mass, ordinary smallestreal eigs, no shift-invert.
geometry=phase_geometry(dimension,N,k,cfg); m=2*N; K=geometry.nu2(:);
y=2*pi*(0:m-1)'/m;
pair=2+exp(.5*cos(y)+1.3*cos(y'+phi));
if dimension==1
    E=pair; count=max(12,2*N+8); maxCount=cfg.maxEigenpairs1D;
else
    E=reshape(pair,m,m,1,1).*reshape(pair,1,1,m,m);
    count=ceil(12*N^2); maxCount=cfg.maxEigenpairs2D;
end
inverseRoot=E.^(-.5); root=E.^.5;
if isfield(anchors,'eigenIndex') && all([anchors.eigenIndex]>0)
    sourceN=max([anchors.sourceN]);
    prediction=(max([anchors.eigenIndex])+cfg.rankMargin)*(N/sourceN)^dimension;
    count=max(count,ceil((1+cfg.rankPadding)*prediction));
end
maxCount=min(maxCount,numel(K)-3); count=min(count,maxCount);
start=cos(sqrt(2)*(1:numel(K))')+1i*sin(sqrt(3)*(1:numel(K))');
opts=struct('issym',true,'isreal',false,'tol',cfg.eigsTolerance, ...
    'maxit',cfg.maxIterations,'v0',start/norm(start));
timer=tic;
while true
    opts.p=min(numel(K)-1,max(count+2,ceil(cfg.krylovFactor*count+1)));
    fprintf('  eigs: d=%d N=%d phi/pi=%.6f, k=%d, basis=%d (%.2f GiB).\n', ...
        dimension,N,phi/pi,count,opts.p,16*numel(K)*opts.p/2^30);
    [Z,D,flag]=eigs(@forward,numel(K),count,'smallestreal',opts);
    values=real(diag(D)); [~,order]=sort(values); ranks=zeros(size(order));
    ranks(order)=1:numel(order);
    for side=1:numel(anchors)
        seed=anchors(side).c; b=mass(seed,root); seedNorm=real(b'*b);
        scores=abs(Z'*b).^2/seedNorm; scores(~isfinite(values))=-Inf;
        [~,best]=max(scores); ids=find(abs(values-values(best))<=cfg.clusterTolerance);
        z=complex(zeros(size(K)));
        for j=ids(:).', z=z+Z(:,j)*(Z(:,j)'*b); end
        [mode,relative]=evaluate(z,seedNorm,b);
        candidateSize=numel(ids); candidateWidth=max(values(ids))-min(values(ids));
        candidateResidual=relative;
        rejected=false;
        if numel(ids)>1 && relative>cfg.residualTolerance
            [mode,relative]=evaluate(Z(:,best),seedNorm,b);
            ids=best; rejected=true;
        end
        mode.Branch=anchors(side).Branch;
        mode.eigenIndex=max(ranks(ids)); mode.sourceN=N;
        mode.solverFlag=flag; mode.eigenpairsComputed=count;
        mode.krylovDimension=opts.p; mode.clusterSize=numel(ids);
        mode.clusterRejected=rejected;
        mode.candidateClusterSize=candidateSize;
        mode.candidateClusterWidth=candidateWidth;
        mode.candidateClusterResidual=candidateResidual;
        mode.accepted=flag==0 && isfinite(relative) && relative<=cfg.residualTolerance ...
            && mode.trackingScore>=cfg.minTracking;
        modes(side)=mode; %#ok<AGROW>
    end
    if all([modes.accepted]), break; end
    if flag~=0
        if opts.maxit==cfg.maxIterations
            clear Z D
            opts.maxit=2*cfg.maxIterations;
            continue;
        end
        break;
    end
    if count==maxCount, break; end
    clear Z D
    count=min(maxCount,max(count+8,ceil(cfg.countGrowth*count)));
end
for side=1:numel(modes), modes(side).solveSeconds=toc(timer); end

    function z=mass(x,weight)
        z=fftshift(fftn(weight.*ifftn(ifftshift(reshape(x,geometry.gridShape)))));
        z=z(:);
    end
    function z=forward(x)
        z=mass(K.*mass(x,inverseRoot),inverseRoot);
    end
    function [mode,relative]=evaluate(z,seedNorm,b)
        z=z/norm(z); c=mass(z,inverseRoot); Mc=mass(c,E);
        normalization=sqrt(real(c'*Mc)); c=c/normalization; Mc=Mc/normalization;
        Kc=K.*c; lambda=real(c'*Kc)/real(c'*Mc); residual=Kc-lambda*Mc;
        relative=norm(residual)/(norm(Kc)+abs(lambda)*norm(Mc));
        mode=geometry; mode.c=c; mode.lambda=lambda;
        mode.algebraicResidual=relative;
        mode.solverResidualScale=norm(mass(residual,inverseRoot))/sqrt(real(c'*Mc));
        mode.trackingScore=min(1,abs(z'*b)^2/(real(z'*z)*seedNorm));
    end
end
