function [meanRef,trace] = qp2_mean(mode,h,cfg)
% Bohr quotients of the actual fixed 4D PM vector, not spectral references.
% The additive density permits two sampled 2D mass actions instead of Q^4.
n = mode.n;
pairModes = numel(n)^2;
C = reshape(mode.c,pairModes,pairModes);
weights = abs(mode.c(:)).^2;
numerator0 = sum(weights.*mode.nu2(:));
if h == 0
    numeratorH = numerator0;
else
    symbol = (2*sin(h*mode.qx(:)/2)/h).^2 ...
        +(2*sin(h*mode.qy(:)/2)/h).^2;
    numeratorH = sum(weights.*symbol);
end
[n1,n2] = ndgrid(n,n);
previousLambda = NaN;
rows = zeros(numel(cfg.meanGrids),4);
for j = 1:numel(cfg.meanGrids)
    Q = cfg.meanGrids(j);
    y = 2*pi*(0:Q-1)'/Q;
    coefficients = fft2(cfg.pairParent(y,y'))/Q^2;
    i = mod(n1(:)-n1(:).',Q)+1;
    k = mod(n2(:)-n2(:).',Q)+1;
    G = coefficients(sub2ind([Q,Q],i,k));
    G = (G+G')/2;
    massAction = G*C+C*G.';
    mass = real(sum(conj(C(:)).*massAction(:)));
    lambda0 = numerator0/mass;
    rows(j,:) = [Q,mass,lambda0,abs(lambda0-previousLambda)];
    previousLambda = lambda0;
end
trace = array2table(rows,'VariableNames',{'Q','Mass','Lambda0','Change'});
massChanges = abs(diff(trace.Mass));
lambdaChanges = abs(diff(trace.Lambda0));
stable = numel(lambdaChanges)>=2 && all(lambdaChanges(end-1:end)<=cfg.meanTolerance);
if isempty(massChanges)
    massScale = Inf;
else
    tail = max(1,numel(massChanges)-1):numel(massChanges);
    massScale = max(massChanges(tail))+100*eps(abs(mass));
end
lambdaH = numeratorH/mass;
scale0 = abs(lambda0)*massScale/mass+100*eps(abs(numerator0))/mass;
scaleH = abs(lambdaH)*massScale/mass+100*eps(abs(numeratorH))/mass;
meanRef = struct('lambda0',lambda0,'lambdaH',lambdaH,'mass',mass, ...
    'massScale',massScale,'Q',Q,'scale0',scale0,'scaleH',scaleH,'stable',stable);
end
