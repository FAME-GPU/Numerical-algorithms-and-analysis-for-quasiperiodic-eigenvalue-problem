function [meanRef,trace] = mean_reference(mode,cfg)
% Bohr-mean quotient of this fixed PM field, not a spectral-edge reference.
% Rational independence of the two physical frequencies identifies the
% infinite-window mean with the torus mean. The Bloch phase cancels in |u|^2.
r = cfg.meanReference;
[n1,n2] = ndgrid(mode.n,mode.n);
nu = cfg.p(1)*(n1(:)+mode.k(1))+cfg.p(2)*(n2(:)+mode.k(2));
weights = abs(mode.c(:)).^2;
numerator0 = sum(weights.*nu.^2);
Q = 2^nextpow2(max(64,8*mode.N));
assert(Q <= r.maxGrid,'The starting mean-reference grid exceeds maxGrid.');
previousLambda = NaN;
confirmations = 0;
rows = cell(0,5);
while true
    C = complex(zeros(Q));
    pos = mod(mode.n,Q)+1;
    C(pos,pos) = reshape(mode.c,numel(mode.n),numel(mode.n));
    U = Q^2*ifft2(C);
    y = 2*pi*(0:Q-1)'/Q;
    density = cfg.parent(y,y');
    massSamples = density.*abs(U).^2;
    mass = mean(massSamples(:));
    lambda0 = numerator0/mass;
    change = abs(lambda0-previousLambda);
    if change <= r.tolerance
        confirmations = confirmations+1;
    else
        confirmations = 0;
    end
    stable = confirmations >= r.confirmations;
    rows(end+1,:) = {Q,mass,lambda0,change,stable}; %#ok<AGROW>
    if stable || 2*Q > r.maxGrid
        break;
    end
    previousLambda = lambda0;
    Q = 2*Q;
end

% These are empirical resolution scales, not certified quadrature bounds.
massChanges = abs(diff(cell2mat(rows(:,2))));
if isempty(massChanges)
    massScale = Inf;
else
    tail = max(1,numel(massChanges)-r.confirmations+1):numel(massChanges);
    massScale = max(massChanges(tail))+100*eps(abs(mass));
end
scale0 = abs(lambda0)*massScale/mass+100*eps(abs(numerator0))/mass;
meanRef = struct('mass',mass,'massScale',massScale, ...
    'lambda0',lambda0,'scale0',scale0,'numerator0',numerator0, ...
    'Q',Q,'stable',stable,'nu',nu,'weights',weights);
trace = cell2table(rows,'VariableNames',{'Q','Mass','Lambda0','Change','Stable'});
end
