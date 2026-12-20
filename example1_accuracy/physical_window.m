function out = physical_window(mode,h,s,L,center,lambdas,cfg)
% Nested windows share one reconstruction on the largest midpoint grid.
L = L(:)';
halfMax = round(max(L)/s);
s = max(L)/halfMax;
halfCounts = round(L/s);
L = halfCounts*s;
count = 2*halfMax;
totals = zeros(numel(L),5+2*numel(lambdas));
cross = complex(zeros(numel(L),2));
for first = 1:cfg.blockSize:count
    ids = (first:min(first+cfg.blockSize-1,count))';
    gridIndex = ids-0.5-halfMax;
    x = center+gridIndex*s;
    [u,f,f0,df] = sample_field(mode,x,h,cfg);
    epsilon = cfg.parent(cfg.p(1)*x,cfg.p(2)*x);
    values = zeros(numel(ids),5+2*numel(lambdas));
    values(:,1:5) = [epsilon.*abs(u).^2,abs(u).*abs(f), ...
        abs(u).*abs(f0),1./epsilon,abs(df).^2./epsilon];
    products = [conj(u).*f,conj(u).*f0];
    for k = 1:numel(lambdas)
        rhs = lambdas(k)*epsilon.*u;
        values(:,5+k) = abs(f-rhs).^2./epsilon;
        values(:,5+numel(lambdas)+k) = abs(f0-rhs).^2./epsilon;
    end
    for j = 1:numel(L)
        keep = abs(gridIndex)<halfCounts(j);
        totals(j,:) = totals(j,:)+sum(values(keep,:),1);
        cross(j,:) = cross(j,:)+sum(products(keep,:),1);
    end
end
[n1,n2] = ndgrid(mode.n,mode.n);
nu = cfg.p(1)*(n1+mode.k(1))+cfg.p(2)*(n2+mode.k(2));
fourth = sum(abs(mode.c).*abs(nu(:)).^4);
out = struct([]);
for j = 1:numel(L)
    total = totals(j,:);
    D = total(1);
    pairing = cross(j,:)/D;
    p = struct('h',h,'s',s,'L',L(j),'center',center, ...
        'samples',2*halfCounts(j),'meanMass',D/(2*halfCounts(j)), ...
        'amp',total(2)/D,'real',real(pairing(1)), ...
        'amp0',total(3)/D,'real0',real(pairing(2)), ...
        'imaginary',imag(pairing(1)));
    p.fdCoefficient = fourth/12*sqrt(total(4)/D);
    p.fdBound = h^2*p.fdCoefficient;
    p.fdChangeAmp = abs(p.amp-p.amp0);
    p.fdChangeReal = abs(p.real-p.real0);
    p.fdResidualScale = sqrt(total(5)/D);
    p.fullResidual = sqrt(total(6:5+numel(lambdas))/D);
    p.continuousResidual = sqrt(total(6+numel(lambdas):end)/D);
    if isempty(out), out=p; else, out(j)=p; end %#ok<AGROW>
end
end
