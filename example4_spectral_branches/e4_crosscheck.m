function check = e4_crosscheck(V,waveNumbers,cfg,physical)
% Independent direct Fourier sum and explicit rectangular FD check.
count = cfg.physical.count;
h = cfg.physical.step;
axisValues = cfg.physical.first+(1:count)'*h;
points = e4_grid(axisValues,cfg.dimension);
ids = unique(round(linspace(1,size(points,1),7)));
r = points(ids,:);
bands = unique([1,min(2,size(V,2)),size(V,2)]);
C = V(:,bands);
directU = exp(1i*r*waveNumbers.')*C;
directF = zeros(size(directU),'like',directU);
for dimension=1:cfg.dimension
    shift = zeros(1,cfg.dimension);
    shift(dimension) = h;
    directF = directF+(2*directU ...
        -exp(1i*(r-shift)*waveNumbers.')*C ...
        -exp(1i*(r+shift)*waveNumbers.')*C)/h^2;
end
testU = physical.u(ids,bands);
testF = physical.f(ids,bands);
check.fieldRelative = norm(testU-directU,'fro')/norm(directU,'fro');
check.fdRelative = norm(testF-directF,'fro')/max(norm(directF,'fro'),eps);
check.fieldAbsolute = max(abs(testU-directU),[],'all');
check.fdAbsolute = max(abs(testF-directF),[],'all');
assert(check.fieldRelative<1e-9 && check.fdAbsolute<1e-7, ...
    'Cached reconstruction and explicit Fourier/FD reconstruction disagree.');
end
