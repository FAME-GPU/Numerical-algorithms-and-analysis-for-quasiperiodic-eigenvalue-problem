function out = qp2_gram_window(mode,h,s,L,center,cfg)
% Finite-field quotients without constructing a 2D spatial sampling grid.
% s>0 preserves the midpoint sum; s=0 denotes continuous window integrals.
% FFT-level changes and material tails are empirical, not certified bounds.
n = mode.n;
[n1,n2] = ndgrid(n,n);
pairSize = numel(n)^2;
C = reshape(mode.c,pairSize,pairSize);
delta1 = n1(:).'-n1(:);
delta2 = n2(:).'-n2(:);
[difference,~,lookup] = unique([delta1(:),delta2(:)],'rows');
lookup = reshape(lookup,pairSize,pairSize);
frequency = difference*cfg.p(:);
C0 = C.*mode.nu2;
Cd = C.*(fd_delta(mode.qx,h)+fd_delta(mode.qy,h));
fourth = sum(abs(C(:)).*(abs(mode.qx(:)).^4+abs(mode.qy(:)).^4));
emin = 2*cfg.oneD.epsilonMin;
data = cfg.gramData;
L = L(:)';
out = struct([]);
for j = 1:numel(L)
    halfWidths = [L(j),cfg.aspect*L(j)];
    Gs = field_gram(frequency,lookup,halfWidths(1),center(1),s);
    Gt = field_gram(frequency,lookup,halfWidths(2),center(2),s);
    fieldMass = real(trace(C'*Gs*C*Gt.'));
    assert(fieldMass>0,'The requested window has nonpositive field mass.');
    numerator0 = real(trace(C'*Gs*C0*Gt.'));
    numeratorDelta = real(trace(C'*Gs*Cd*Gt.'));
    masses = zeros(numel(data),1);
    quotients = zeros(numel(data),2);
    for k = 1:numel(data)
        Es = material_gram(difference,lookup,halfWidths(1),center(1),s,data(k),cfg);
        Et = material_gram(difference,lookup,halfWidths(2),center(2),s,data(k),cfg);
        mass = real(trace(C'*Es*C*Gt.')+trace(C'*Gs*C*Et.'));
        assert(mass>0,'The sampled Fourier material gives nonpositive window mass.');
        masses(k) = mass;
        quotients(k,1) = numerator0/mass;
        quotients(k,2) = quotients(k,1)+numeratorDelta/mass;
    end
    massChanges = abs(diff(masses));
    quotientChanges = abs(diff(quotients,1,1));
    mass = masses(end);
    real0 = quotients(end,1);
    realH = quotients(end,2);
    tailMass = 2*data(end).tail*fieldMass;
    if tailMass<mass
        tailQuotient = max(abs([real0,realH]))*tailMass/(mass-tailMass);
    else
        tailQuotient = Inf;
    end
    if isempty(massChanges)
        massChange = Inf;
        quotientChange = Inf;
    else
        tail = max(1,numel(massChanges)-1):numel(massChanges);
        massChange = max(massChanges(tail));
        quotientChange = max(max(quotientChanges(tail,:)));
    end
    massScale = massChange+tailMass+100*eps(abs(mass));
    gramScale = quotientChange+tailQuotient+100*eps(max(abs([real0,realH])));
    massTolerance = cfg.gramTolerance*max(1,abs(mass));
    stable = numel(massChanges)>=2 && gramScale<=cfg.gramTolerance ...
        && massScale<=massTolerance;
    fdCoefficient = fourth/(12*emin*sqrt(fieldMass));
    samples = NaN;
    if s>0
        samples = 4*round(halfWidths(1)/s)*round(halfWidths(2)/s);
    end
    q = struct('h',h,'s',s,'L',L(j),'center1',center(1),'center2',center(2), ...
        'samples',samples,'real',realH,'real0',real0,'meanMass',mass, ...
        'fieldMass',fieldMass,'fdCoefficient',fdCoefficient, ...
        'fdBound',h^2*fdCoefficient,'fdChange',abs(numeratorDelta/mass), ...
        'gramScale',gramScale,'gramStable',stable,'massScale',massScale, ...
        'gramQ',data(end).Q);
    if isempty(out), out=q; else, out(j)=q; end %#ok<AGROW>
end
end

function G = field_gram(frequency,lookup,L,center,s)
values = window_kernel(frequency,L,center,s);
G = values(lookup);
G = (G+G')/2;
end

function G = material_gram(difference,lookup,L,center,s,data,cfg)
% Form integer sums before projecting frequencies, including exact zeros.
frequency = cfg.p(1)*(difference(:,1)+data.index(:,1).') ...
    +cfg.p(2)*(difference(:,2)+data.index(:,2).');
values = window_kernel(frequency,L,center,s)*data.coeff;
G = values(lookup);
G = (G+G')/2;
end

function value = window_kernel(frequency,L,center,s)
phase = exp(1i*frequency*center);
if s==0
    value = phase.*sinx_over_x(frequency*L);
else
    count = 2*round(L/s);
    theta = frequency*s;
    turns = round(theta/(2*pi));
    wrapped = theta-2*pi*turns;
    aliasSign = 1-2*mod(turns*(count-1),2);
    value = phase.*aliasSign.*sinx_over_x(count*wrapped/2) ...
        ./sinx_over_x(wrapped/2);
end
end

function value = sinx_over_x(x)
value = ones(size(x));
small = abs(x)<1e-4;
t = x(small).^2;
value(small) = 1+t.*(-1/6+t.*(1/120-t/5040));
value(~small) = sin(x(~small))./x(~small);
end

function delta = fd_delta(q,h)
if h==0
    delta = zeros(size(q));
    return;
end
z = h*q;
delta = (2*sin(z/2)/h).^2-q.^2;
small = abs(z)<0.1;
t = z(small).^2;
delta(small) = q(small).^2.*t.*(-1/12 ...
    +t.*(1/360+t.*(-1/20160+t/1814400)));
end
