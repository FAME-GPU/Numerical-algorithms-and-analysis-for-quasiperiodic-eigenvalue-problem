function [out,binding] = e3_apply_plan(mode,cfg,plan,binding)
% New vectors are bound afresh; plans contain no field coefficients or RQ.
if nargin<4 || isempty(binding)
    binding = bind_field(mode,cfg);
else
    assert(isequal(binding.c,mode.c(:)),'A binding belongs to one fixed vector.');
end
out = [];
if isempty(plan), return; end
assert(plan.Dimension==cfg.dimension && plan.N==mode.N && isequal(plan.n,mode.n) ...
    && isequal(plan.k(:),mode.k(:)),'The plan and field use different bases.');
if isKey(binding.Masses,plan.Key)
    info = binding.Masses(plan.Key);
    binding.Stats.PairingHits = binding.Stats.PairingHits+1;
else
    info = bind_geometry(binding,plan,cfg);
    binding.Masses(plan.Key) = info;
    binding.Stats.PairingBuilds = binding.Stats.PairingBuilds+1;
end
key = sprintf('%.17g',plan.h);
if isKey(binding.Operators,key)
    delta = binding.Operators(key);
    binding.Stats.OperatorHits = binding.Stats.OperatorHits+1;
else
    symbol = fd_delta(binding.qx,plan.h);
    if cfg.dimension==2
        delta = symbol+fd_delta(binding.qy,plan.h);
    elseif plan.h==0
        delta = zeros(size(binding.W));
    else
        delta = fft_linear(conj(rot90(binding.C,2)),binding.C.*symbol);
        binding.Stats.FFTConvolutions = binding.Stats.FFTConvolutions+1;
    end
    binding.Operators(key) = delta;
    binding.Stats.OperatorBuilds = binding.Stats.OperatorBuilds+1;
end
if cfg.dimension==1
    numerator0 = real(sum(binding.Z0(:).*plan.FieldKernel(:)));
    increment = real(sum(delta(:).*plan.FieldKernel(:)));
else
    numerator0 = real(sum(info.PairWeights(:).*binding.nu2(:)));
    increment = real(sum(info.PairWeights(:).*delta(:)));
end
values = [numerator0,numerator0+increment]./info.Masses;
mass = info.Masses(end);
tailScale = Inf;
if info.TailMass<mass
    tailScale = max(abs(values(end,:)))*info.TailMass/(mass-info.TailMass);
end
changes = abs(diff(values,1,1));
valueChange = Inf;
if ~isempty(changes)
    ids = max(1,size(changes,1)-1):size(changes,1);
    valueChange = max(max(changes(ids,:)));
end
scale = valueChange+tailScale+100*eps(max(abs(values(end,:))));
stable = numel(info.Masses)>=3 && scale<=cfg.gramTolerance ...
    && info.MassScale<=cfg.gramTolerance*max(1,abs(mass));
coefficient = binding.Fourth/(12*binding.EpsilonMin*sqrt(info.FieldMass));
samples = NaN;
if plan.s>0
    samples = 2*round(plan.L/plan.s);
    if cfg.dimension==2, samples=samples*2*round(cfg.aspect*plan.L/plan.s); end
end
center2 = 0;
if cfg.dimension==2, center2=plan.center(2); end
signedChange = increment/mass;
out = struct('h',plan.h,'s',plan.s,'L',plan.L,'center1',plan.center(1), ...
    'center2',center2,'samples',samples,'real',values(end,1)+signedChange, ...
    'real0',values(end,1),'meanMass',mass,'fieldMass',info.FieldMass, ...
    'fdCoefficient',coefficient,'fdBound',plan.h^2*coefficient, ...
    'fdChange',abs(signedChange),'gramScale',scale,'gramStable',stable, ...
    'massScale',info.MassScale,'gramQ',plan.QGrids(end),'signedFDChange',signedChange);
binding.Stats.Evaluations = binding.Stats.Evaluations+1;
end

function binding = bind_field(mode,cfg)
n = mode.n;
if cfg.dimension==1
    C = reshape(mode.c,numel(n),numel(n));
    [n1,n2] = ndgrid(n,n);
    qx = cfg.p(1)*(n1+mode.k(1))+cfg.p(2)*(n2+mode.k(2));
    qy = [];
    nu2 = qx.^2;
    W = fft_linear(conj(rot90(C,2)),C);
    W = (W+conj(rot90(W,2)))/2;
    Z0 = fft_linear(conj(rot90(C,2)),C.*nu2);
    fourth = sum(abs(C(:)).*abs(qx(:)).^4);
    emin = cfg.base1D.epsilonMin;
    convolutions = 2;
else
    C = reshape(mode.c,numel(n)^2,numel(n)^2);
    qx = mode.qx; qy = mode.qy; nu2 = mode.nu2;
    W = []; Z0 = [];
    fourth = sum(abs(C(:)).*(abs(qx(:)).^4+abs(qy(:)).^4));
    emin = 2*cfg.base2D.oneD.epsilonMin;
    convolutions = 0;
end
stats = struct('PairingBuilds',0,'PairingHits',0,'OperatorBuilds',0, ...
    'OperatorHits',0,'FFTConvolutions',convolutions,'Evaluations',0);
binding = struct('c',mode.c(:),'C',C,'W',W,'Z0',Z0,'qx',qx,'qy',qy, ...
    'nu2',nu2,'Fourth',fourth,'EpsilonMin',emin,'Stats',stats, ...
    'Masses',containers.Map('KeyType','char','ValueType','any'), ...
    'Operators',containers.Map('KeyType','char','ValueType','any'));
end

function info = bind_geometry(binding,plan,cfg)
C = binding.C;
masses = zeros(numel(plan.QGrids),1);
if cfg.dimension==1
    fieldMass = real(sum(binding.W(:).*plan.FieldKernel(:)));
    for q = 1:numel(masses)
        H = plan.MaterialWeights{q};
        masses(q) = real(sum(binding.W(:).*H(:)));
    end
    pairWeights = [];
else
    pairWeights = C.*(plan.FieldGram1.'*conj(C)*plan.FieldGram2);
    fieldMass = real(sum(pairWeights(:)));
    for q = 1:numel(masses)
        action = plan.MaterialGram1{q}*C*plan.FieldGram2.' ...
            +plan.FieldGram1*C*plan.MaterialGram2{q}.';
        masses(q) = real(sum(conj(C(:)).*action(:)));
    end
end
assert(fieldMass>0 && all(masses>0),'The window has nonpositive sampled energy.');
tailMass = cfg.dimension*plan.MaterialTail(end)*fieldMass;
changes = abs(diff(masses));
massChange = Inf;
if ~isempty(changes)
    ids = max(1,numel(changes)-1):numel(changes);
    massChange = max(changes(ids));
end
info = struct('Masses',masses,'FieldMass',fieldMass,'PairWeights',pairWeights, ...
    'TailMass',tailMass,'MassScale',massChange+tailMass+100*eps(abs(masses(end))));
end

function C = fft_linear(A,B)
sz = size(A)+size(B)-1;
p = 2.^nextpow2(sz);
C = ifft2(fft2(A,p(1),p(2)).*fft2(B,p(1),p(2)));
C = C(1:sz(1),1:sz(2));
end

function delta = fd_delta(q,h)
if h==0, delta=zeros(size(q)); return; end
z = h*q;
delta = (2*sin(z/2)/h).^2-q.^2;
small = abs(z)<0.1;
t = z(small).^2;
delta(small) = q(small).^2.*t.*(-1/12 ...
    +t.*(1/360+t.*(-1/20160+t/1814400)));
end
