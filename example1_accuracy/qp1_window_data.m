function data = qp1_window_data(cfg)
% Material coefficients are obtained from sampled FFTs.
data = struct([]);
for Q = [32,64,128]
    y = 2*pi*(0:Q-1)'/Q;
    coefficients = fft2(cfg.parent(y,y'))/Q^2;
    n = (-Q/2+1:Q/2-1)';
    pos = mod(n,Q)+1;
    balanced = coefficients(pos,pos);
    balanced = (balanced+conj(flipud(fliplr(balanced))))/2;
    [n1,n2] = ndgrid(n,n);
    keep = abs(balanced)>1e-15;
    indices = [n1(keep),n2(keep)];
    row = struct('Q',Q,'index',indices,'coeff',balanced(keep));
    if isempty(data), data=row; else, data(end+1)=row; end %#ok<AGROW>
end
end
