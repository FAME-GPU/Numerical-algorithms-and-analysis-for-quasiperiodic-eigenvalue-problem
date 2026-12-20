function out = qp2_window(mode,h,s,L,center,lambdas,cfg)
% Integrate the actual 2D field on nested rectangles in rotated coordinates.
L = L(:)';
half1 = round(L/s);
half2 = round(cfg.aspect*L/s);
maxHalf1 = max(half1);
maxHalf2 = max(half2);
count1 = 2*maxHalf1;
count2 = 2*maxHalf2;
index2 = (1:count2)'-0.5-maxHalf2;
x2 = center(2)+index2*s;
E2 = exp(1i*x2*mode.b(:).');
E2T = E2.';
epsilon2 = cfg.pairParent(cfg.p(1)*x2,cfg.p(2)*x2);
C0 = mode.C.*mode.nu2;
if h~=0
    Cd = mode.C.*(fd_delta(mode.qx,h)+fd_delta(mode.qy,h));
end
totals = zeros(numel(L),3+2*numel(lambdas));
cross = complex(zeros(numel(L),2));
for first = 1:cfg.blockRows:count1
    ids = (first:min(first+cfg.blockRows-1,count1))';
    index1 = ids-0.5-maxHalf1;
    x1 = center(1)+index1*s;
    E1 = exp(1i*x1*mode.a(:).');
    u = (E1*mode.C)*E2T;
    f0 = (E1*C0)*E2T;
    if h==0
        df = zeros(size(u));
    else
        df = (E1*Cd)*E2T;
    end
    f = f0+df;
    epsilon1 = cfg.pairParent(cfg.p(1)*x1,cfg.p(2)*x1);
    epsilon = epsilon1+epsilon2.';
    for j = 1:numel(L)
        keep1 = abs(index1)<half1(j);
        if ~any(keep1), continue; end
        keep2 = abs(index2)<half2(j);
        uj = u(keep1,keep2);
        fj = f(keep1,keep2);
        f0j = f0(keep1,keep2);
        dfj = df(keep1,keep2);
        ej = epsilon(keep1,keep2);
        mass = ej.*abs(uj).^2;
        inverseMass = 1./ej;
        fdSquare = abs(dfj).^2./ej;
        totals(j,1:3) = totals(j,1:3) ...
            +[sum(mass(:)),sum(inverseMass(:)),sum(fdSquare(:))];
        paired = conj(uj).*fj;
        paired0 = conj(uj).*f0j;
        cross(j,:) = cross(j,:)+[sum(paired(:)),sum(paired0(:))];
        for k = 1:numel(lambdas)
            rhs = lambdas(k)*ej.*uj;
            squared = abs(fj-rhs).^2./ej;
            squared0 = abs(f0j-rhs).^2./ej;
            totals(j,3+k) = totals(j,3+k)+sum(squared(:));
            totals(j,3+numel(lambdas)+k) = ...
                totals(j,3+numel(lambdas)+k)+sum(squared0(:));
        end
    end
end
fourth = sum(abs(mode.C(:)).*(abs(mode.qx(:)).^4+abs(mode.qy(:)).^4));
out = struct([]);
for j = 1:numel(L)
    D = totals(j,1);
    pairs = cross(j,:)/D;
    samples = 4*half1(j)*half2(j);
    p = struct('h',h,'s',s,'L',L(j),'center1',center(1),'center2',center(2), ...
        'samples',samples,'real',real(pairs(1)),'real0',real(pairs(2)), ...
        'meanMass',D/samples);
    p.fdCoefficient = fourth/12*sqrt(totals(j,2)/D);
    p.fdBound = h^2*p.fdCoefficient;
    p.fdChange = abs(p.real-p.real0);
    p.fdResidualScale = sqrt(totals(j,3)/D);
    p.fullResidual = sqrt(totals(j,4:3+numel(lambdas))/D);
    p.continuousResidual = sqrt(totals(j,4+numel(lambdas):end)/D);
    if isempty(out), out=p; else, out(j)=p; end %#ok<AGROW>
end
end

function delta = fd_delta(q,h)
z = h*q;
delta = (2*sin(z/2)/h).^2-q.^2;
small = abs(z)<0.1;
t = z(small).^2;
delta(small) = q(small).^2.*t.*(-1/12 ...
    +t.*(1/360+t.*(-1/20160+t/1814400)));
end
