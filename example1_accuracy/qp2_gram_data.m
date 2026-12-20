function data = qp2_gram_data(cfg)
% Sampled material Fourier expansions; tail scales are empirical protections.
data = struct([]);
for j = 1:numel(cfg.gramGrids)
    Q = cfg.gramGrids(j);
    y = 2*pi*(0:Q-1)'/Q;
    coefficients = fft2(cfg.pairParent(y,y'))/Q^2;
    K = floor((Q-1)/2);
    n = (-K:K)';
    pos = mod(n,Q)+1;
    balanced = coefficients(pos,pos);
    balanced = (balanced+conj(flipud(fliplr(balanced))))/2;
    [n1,n2] = ndgrid(n,n);
    keep = abs(balanced)>cfg.gramCoefficientTolerance;
    omitted = sum(abs(balanced(~keep)));
    boundary = abs(n1)==K | abs(n2)==K;
    boundaryTail = sum(abs(balanced(boundary)));
    nyquistTail = 0;
    if mod(Q,2)==0
        nyquist = false(Q);
        nyquist(Q/2+1,:) = true;
        nyquist(:,Q/2+1) = true;
        nyquistTail = sum(abs(coefficients(nyquist)));
    end
    indices = [n1(keep),n2(keep)];
    row = struct('Q',Q,'coeff',balanced(keep), ...
        'freq',indices*cfg.p(:),'index',indices, ...
        'tail',omitted+nyquistTail+boundaryTail, ...
        'omittedTail',omitted,'nyquistTail',nyquistTail, ...
        'boundaryTail',boundaryTail);
    if isempty(data), data=row; else, data(j)=row; end %#ok<AGROW>
end
end
