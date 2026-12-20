function post = phase_rq(mode,phi,cfg)
% Physical real-part RQ on midpoint windows, with FFT-sampled material.
% In 2D the window coordinates are s=R*r. No product-field assumption is used.
n = mode.n(:); m = numel(n); d = -(m-1):m-1;
[a,b] = ndgrid(n,n); [da,db] = ndgrid(d,d);
p = cfg.p(:); dimension = mode.dimension;
omega = p(1)*da+p(2)*db;
Q0 = max(cfg.materialQ0,2^nextpow2(4*mode.N));
Qgrid = Q0*2.^(0:2);
material = cell(1,3); meanMass = zeros(1,3);

if dimension == 1
    C = reshape(mode.c,m,m);
    qx = p(1)*(a+mode.k(1))+p(2)*(b+mode.k(2));
    qy = []; nu2 = qx.^2;
    W = linear_fft(conj(rot90(C,2)),C);
    W = (W+conj(rot90(W,2)))/2;
    Z = linear_fft(conj(rot90(C,2)),C.*nu2);
    delta = linear_fft(conj(rot90(C,2)),C.*fd_delta(qx,cfg.fdStep));
    deltaHalf = linear_fft(conj(rot90(C,2)),C.*fd_delta(qx,cfg.fdStep/2));
    absoluteW = real(linear_fft(abs(rot90(C,2)),abs(C)));
    absoluteZ = real(linear_fft(abs(rot90(C,2)),abs(C).*nu2));
    fourth = sum(abs(C(:)).*abs(qx(:)).^4);
    epsilonMin = 2+exp(-1.8);
else
    C = reshape(mode.c,m^2,m^2);
    pair1 = p(1)*(a(:)+mode.k(1))+p(2)*(b(:)+mode.k(2));
    pair2 = p(1)*(a(:)+mode.k(3))+p(2)*(b(:)+mode.k(4));
    if isfield(mode,'qx') && isfield(mode,'qy')
        qx = reshape(mode.qx,size(C)); qy = reshape(mode.qy,size(C));
    else
        qx = cfg.R(1,1)*pair1+cfg.R(2,1)*pair2.';
        qy = cfg.R(1,2)*pair1+cfg.R(2,2)*pair2.';
    end
    nu2 = qx.^2+qy.^2;
    delta = fd_delta(qx,cfg.fdStep)+fd_delta(qy,cfg.fdStep);
    deltaHalf = fd_delta(qx,cfg.fdStep/2)+fd_delta(qy,cfg.fdStep/2);
    fourth = sum(abs(C(:)).*(qx(:).^4+qy(:).^4));
    epsilonMin = (2+exp(-1.8))^2;
    lookup = sub2ind([2*m-1,2*m-1], ...
        a(:).'-a(:)+m,b(:).'-b(:)+m);
end

for j = 1:3
    Q = Qgrid(j); y = 2*pi*(0:Q-1)'/Q;
    E = fft2(2+exp(.5*cos(y)+1.3*cos(y'+phi)))/Q^2;
    material{j} = material_box(E,cfg.materialTolerance);
    if dimension == 1
        G = E(sub2ind([Q,Q],mod(-da,Q)+1,mod(-db,Q)+1));
        meanMass(j) = real(sum(W(:).*G(:)));
    else
        G = E(sub2ind([Q,Q],mod(a(:)-a(:).',Q)+1, ...
            mod(b(:)-b(:).',Q)+1));
        G = (G+G')/2;
        meanMass(j) = real(sum(conj(C(:)).*reshape(G*C*G.',[],1)));
    end
end

coefficientEnergy = abs(C).^2;
meanNumerator = sum(coefficientEnergy(:).*nu2(:));
meanIncrement = sum(coefficientEnergy(:).*reshape( ...
    fd_delta(qx,cfg.fdStep)+fd_delta(qy,cfg.fdStep),[],1));
meanValues = (meanNumerator+meanIncrement)./meanMass;

window = evaluate(cfg.spacing);
fine = evaluate(cfg.spacing/2);
integral = evaluate(0);
post = struct('RealRQ',window.value,'ContinuousRQ',window.continuous, ...
    'MeanRQ',meanValues(end),'ContinuousMeanRQ',meanNumerator/meanMass(end), ...
    'SamplingScale',max(abs(window.value-[fine.value,integral.value])), ...
    'FDScale',cfg.fdStep^2*fourth/(12*epsilonMin*sqrt(window.fieldMass)), ...
    'FDChange',abs(window.increment-window.halfIncrement)/window.mass, ...
    'MaterialScale',window.materialScale,'RoundoffScale',window.roundoffScale, ...
    'MeanDistance',abs(window.value-meanValues(end)), ...
    'MeanMaterialScale',max(abs(diff(meanValues))), ...
    'h',cfg.fdStep,'s',cfg.spacing,'L',cfg.L,'MaterialQ',Qgrid(end), ...
    'SampledMass',window.mass,'FieldMass',window.fieldMass);
post.EvaluationScale = post.SamplingScale+post.FDScale ...
    +post.MaterialScale+post.RoundoffScale;

    function out = evaluate(spacing)
        [K1,H1,A1] = direction_weights(material,d,p,cfg.L,spacing);
        masses = zeros(1,3);
        if dimension == 1
            fieldMass = real(sum(W(:).*K1(:)));
            numerator = real(sum(Z(:).*K1(:)));
            increment = real(sum(delta(:).*K1(:)));
            halfIncrement = real(sum(deltaHalf(:).*K1(:)));
            for level = 1:3
                masses(level) = real(sum(W(:).*H1{level}(:)));
            end
            absoluteNumerator = sum(absoluteZ(:).*abs(K1(:)));
            absoluteMass = sum(absoluteW(:).*A1{end}(:));
            operationCount = numel(W)+100+32*log2(max(Qgrid));
        else
            [K2,H2,A2] = direction_weights(material,d,p,cfg.aspect*cfg.L,spacing);
            G1 = hermitian(K1(lookup)); G2 = hermitian(K2(lookup));
            weights = C.*(G1.'*conj(C)*G2);
            fieldMass = real(sum(weights(:)));
            numerator = real(sum(weights(:).*nu2(:)));
            increment = real(sum(weights(:).*delta(:)));
            halfIncrement = real(sum(weights(:).*deltaHalf(:)));
            for level = 1:3
                B1 = hermitian(H1{level}(lookup));
                B2 = hermitian(H2{level}(lookup));
                action = B1*C*B2.';
                masses(level) = real(sum(conj(C(:)).*action(:)));
            end
            absoluteWeights = abs(C).*(abs(G1).'*abs(C)*abs(G2));
            absoluteNumerator = sum(absoluteWeights(:).*nu2(:));
            boundAction = A1{end}(lookup)*abs(C)*A2{end}(lookup).';
            absoluteMass = sum(abs(C(:)).*boundAction(:));
            operationCount = numel(C)+2*size(C,1)+100+32*log2(max(Qgrid));
        end
        mass = masses(end); values = (numerator+increment)./masses;
        tail = material{end}.tail;
        if dimension == 2, tail = 2*(2+exp(1.8))*tail+tail^2; end
        tailMass = tail*fieldMass;
        materialScale = max(abs(diff(values)));
        if tailMass < mass
            materialScale = materialScale+abs(values(end))*tailMass/(mass-tailMass);
        else
            materialScale = Inf;
        end
        % Numerical scales, not certified bounds for FFT aliasing or roundoff.
        gamma = operationCount*eps/(1-operationCount*eps);
        roundoff = gamma*(absoluteNumerator+abs(values(end))*absoluteMass)/mass ...
            +100*eps(max(abs(values(end)),realmin));
        out = struct('value',values(end),'continuous',numerator/mass, ...
            'numerator',numerator,'increment',increment, ...
            'halfIncrement',halfIncrement,'mass',mass, ...
            'fieldMass',fieldMass,'materialScale',materialScale, ...
            'roundoffScale',roundoff);
    end
end

function box = material_box(E,tolerance)
% Retain sampled Fourier coefficients; estimate omitted and edge tails.
Q = size(E,1); K = floor((Q-1)/2); n = (-K:K)';
B = E(mod(n,Q)+1,mod(n,Q)+1);
B = (B+conj(rot90(B,2)))/2;
[i,j] = ndgrid(n,n); keep = abs(B)>tolerance;
edge = abs(i)==K | abs(j)==K;
tail = sum(abs(B(~keep)))+sum(abs(B(edge)));
if mod(Q,2) == 0
    nyquist = false(Q); nyquist(Q/2+1,:) = true; nyquist(:,Q/2+1) = true;
    tail = tail+sum(abs(E(nyquist)));
end
radius = max([abs(i(keep));abs(j(keep))]);
id = K+1+(-radius:radius);
B(~keep) = 0;
box = struct('coeff',B(id,id),'low',[-radius,-radius], ...
    'high',[radius,radius],'tail',tail);
end

function [K,H,A] = direction_weights(material,d,p,L,spacing)
[i,j] = ndgrid(d,d); K = window_kernel(p(1)*i+p(2)*j,L,spacing);
H = cell(1,numel(material)); A = H;
for level = 1:numel(material)
    box = material{level};
    [i,j] = ndgrid(d(1)+box.low(1):d(end)+box.high(1), ...
        d(1)+box.low(2):d(end)+box.high(2));
    moments = window_kernel(p(1)*i+p(2)*j,L,spacing);
    product = linear_fft(moments,rot90(box.coeff,2));
    absoluteProduct = real(linear_fft(abs(moments),abs(rot90(box.coeff,2))));
    sz = size(box.coeff); ids = sz(1)+(0:numel(d)-1); jds = sz(2)+(0:numel(d)-1);
    weights = product(ids,jds);
    H{level} = (weights+conj(rot90(weights,2)))/2;
    A{level} = max(0,absoluteProduct(ids,jds));
end
end

function value = window_kernel(omega,L,spacing)
if spacing == 0
    value = sinc0(omega*L);
else
    count = 2*round(L/spacing);
    theta = omega*spacing;
    turns = round(theta/(2*pi)); wrapped = theta-2*pi*turns;
    parity = 1-2*mod(turns*(count-1),2);
    value = parity.*sinc0(count*wrapped/2)./sinc0(wrapped/2);
end
end

function value = sinc0(x)
value = ones(size(x)); small = abs(x)<1e-4;
t = x(small).^2;
value(small) = 1+t.*(-1/6+t.*(1/120-t/5040));
value(~small) = sin(x(~small))./x(~small);
end

function delta = fd_delta(q,h)
if isempty(q), delta = 0; return; end
if h == 0, delta = zeros(size(q)); return; end
z = h*q; delta = (2*sin(z/2)/h).^2-q.^2;
small = abs(z)<.1; t = z(small).^2;
delta(small) = q(small).^2.*t.*(-1/12+t.*(1/360+t.*(-1/20160+t/1814400)));
end

function C = linear_fft(A,B)
sz = size(A)+size(B)-1; padded = 2.^nextpow2(sz);
C = ifft2(fft2(A,padded(1),padded(2)).*fft2(B,padded(1),padded(2)));
C = C(1:sz(1),1:sz(2));
end

function G = hermitian(G)
G = (G+G')/2;
end
