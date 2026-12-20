function field = e3_field(mode,cfg,imported)
% Cache integration operators and pairings, never eigenvalue answers.
n = mode.n;
m = numel(n);
[n1,n2] = ndgrid(n,n);
d1 = n1(:).'-n1(:);
d2 = n2(:).'-n2(:);
side = 2*m-1;
lookup = sub2ind([side,side],d1+m,d2+m);
[a,b] = ndgrid(-(m-1):m-1,-(m-1):m-1);
frequency = cfg.p(1)*a+cfg.p(2)*b;
parent = cfg.base1D.parent;
if cfg.dimension==2, parent=cfg.base2D.pairParent; end
signature = struct('Dimension',cfg.dimension,'N',mode.N,'n',n,'k',mode.k, ...
    'p',cfg.p,'R',cfg.R,'aspect',cfg.aspect,'Parent',func2str(parent));
geometry = containers.Map('KeyType','char','ValueType','any');
counters = struct('GeometryBuilds',0,'GeometryHits',0,'MaterialFFTBuilds',0, ...
    'MaterialConvolutions',0,'MeanFFTBuilds',0,'MeanBindings',0,'MeanHits',0,'Probes',0);
meanOperators = {};
lockedMean = nargin>=3 && ~isempty(imported);
if lockedMean
    assert(isequaln(signature,imported.Signature),'The fixed plan uses a different model or basis.');
    data = imported.MaterialData;
    boxes = imported.MaterialBoxes;
    for geometryIndex = 1:numel(imported.Geometry)
        item = imported.Geometry{geometryIndex};
        geometry(item.Key) = item;
    end
    meanOperators = imported.MeanOperators;
else
    startQ = max([32,2^nextpow2(4*mode.N),min(cfg.gramGrids)]);
    grids = startQ*2.^(0:2);
    grids = grids(grids<=cfg.maxMaterialQ);
    material = struct('p',cfg.p,'pairParent',parent,'gramGrids',grids, ...
        'gramCoefficientTolerance',cfg.gramCoefficientTolerance);
    data = qp2_gram_data(material);
    counters.MaterialFFTBuilds = numel(data);
    boxes = cell(numel(data),1);
    for materialIndex = 1:numel(data)
        low = min(data(materialIndex).index,[],1);
        high = max(data(materialIndex).index,[],1);
        sz = high-low+1;
        values = complex(zeros(sz));
        ids = sub2ind(sz,data(materialIndex).index(:,1)-low(1)+1, ...
            data(materialIndex).index(:,2)-low(2)+1);
        values(ids) = data(materialIndex).coeff;
        boxes{materialIndex} = struct('low',low,'high',high,'coeff',values);
    end
end
[~,binding] = e3_apply_plan(mode,cfg,[]);
probeProduct = [];
probeFrequency = [];
probeTail = Inf;
if cfg.dimension==1
    box = boxes{end};
    probeProduct = fft_linear(binding.W,box.coeff);
    [probeI,probeJ] = ndgrid(-(m-1)+box.low(1):m-1+box.high(1), ...
        -(m-1)+box.low(2):m-1+box.high(2));
    probeFrequency = cfg.p(1)*probeI+cfg.p(2)*probeJ;
    changes = zeros(max(0,numel(boxes)-1),1);
    for changeIndex = 1:numel(changes)
        changes(changeIndex)=box_difference(boxes{changeIndex},boxes{changeIndex+1});
    end
    if ~isempty(changes)
        ids = max(1,numel(changes)-1):numel(changes);
        probeTail = max(changes(ids))+data(end).tail;
    end
    counters.MaterialConvolutions = counters.MaterialConvolutions+1;
end
meanData = [];
meanTrace = table();
field = struct('evaluate',@evaluate,'mean',@mean_value,'meanTrace',@mean_trace, ...
    'stats',@cache_stats,'exportPlan',@export_plan,'plan',@single_plan, ...
    'probe',@probe,'applyPlan',@(fresh,plan) e3_apply_plan(fresh,cfg,plan));

    function out = evaluate(h,s,L,center)
        out = struct([]);
        for j = 1:numel(L)
            plan = single_plan(h,s,L(j),center);
            [q,binding] = e3_apply_plan(mode,cfg,plan,binding);
            if isempty(out), out=q; else, out(j)=q; end %#ok<AGROW>
        end
    end

    function out = probe(L,center)
        counters.Probes = counters.Probes+numel(L);
        if cfg.dimension==2
            out = evaluate(0,0,L,center);
            return;
        end
        out = struct([]);
        for j = 1:numel(L)
            K = kernel(frequency,L(j),center,0);
            materialK = kernel(probeFrequency,L(j),center,0);
            fieldMass = real(sum(binding.W(:).*K(:)));
            mass = real(sum(probeProduct(:).*materialK(:)));
            numerator = real(sum(binding.Z0(:).*K(:)));
            value = numerator/mass;
            tailMass = probeTail*fieldMass;
            scale = Inf;
            if tailMass<mass
                scale = abs(value)*tailMass/(mass-tailMass)+100*eps(abs(value));
            end
            q = struct('L',L(j),'real0',value,'real',value,'meanMass',mass, ...
                'fieldMass',fieldMass,'gramScale',scale, ...
                'gramStable',numel(data)>=3 && scale<=cfg.gramTolerance);
            if isempty(out), out=q; else, out(j)=q; end %#ok<AGROW>
        end
    end

    function plan = single_plan(h,s,L,center)
        key = sprintf('%.17g,',[L,s,center(:).']);
        if isKey(geometry,key)
            plan = geometry(key);
            counters.GeometryHits = counters.GeometryHits+1;
        else
            [K1,H1] = direction_weights(L,center(1),s);
            plan = struct('Key',key,'N',mode.N,'n',n,'k',mode.k, ...
                'Dimension',cfg.dimension,'h',0,'s',s,'L',L,'center',center, ...
                'QGrids',[data.Q],'MaterialTail',[data.tail], ...
                'FieldKernel',[],'MaterialWeights',{{}}, ...
                'FieldGram1',[],'FieldGram2',[], ...
                'MaterialGram1',{{}},'MaterialGram2',{{}});
            if cfg.dimension==1
                plan.FieldKernel = K1;
                plan.MaterialWeights = H1;
            else
                [K2,H2] = direction_weights(cfg.aspect*L,center(2),s);
                plan.FieldGram1 = hermitian(K1(lookup));
                plan.FieldGram2 = hermitian(K2(lookup));
                plan.MaterialGram1 = cell(size(H1));
                plan.MaterialGram2 = cell(size(H2));
                for q = 1:numel(data)
                    plan.MaterialGram1{q} = hermitian(H1{q}(lookup));
                    plan.MaterialGram2{q} = hermitian(H2{q}(lookup));
                end
            end
            geometry(key) = plan;
            counters.GeometryBuilds = counters.GeometryBuilds+1;
        end
        plan.h = h;
    end

    function [K,H] = direction_weights(L,center,s)
        K = kernel(frequency,L,center,s);
        H = cell(numel(boxes),1);
        for q = 1:numel(boxes)
            box = boxes{q};
            [i,j] = ndgrid(-(m-1)+box.low(1):m-1+box.high(1), ...
                -(m-1)+box.low(2):m-1+box.high(2));
            moments = kernel(cfg.p(1)*i+cfg.p(2)*j,L,center,s);
            product = fft_linear(moments,rot90(box.coeff,2));
            sz = size(box.coeff);
            weights = product(sz(1):sz(1)+side-1,sz(2):sz(2)+side-1);
            H{q} = (weights+conj(rot90(weights,2)))/2;
            counters.MaterialConvolutions = counters.MaterialConvolutions+1;
        end
    end

    function value = mean_value(h)
        if isempty(meanData)
            masses = [];
            rows = cell(0,6);
            passes = 0;
            previous = NaN;
            Q = max(32,2^nextpow2(4*mode.N));
            index = 1;
            while true
                if index<=numel(meanOperators)
                    operator = meanOperators{index};
                    Q = operator.Q;
                else
                    if lockedMean
                        Q = meanOperators{end}.Q;
                        break;
                    end
                    y = 2*pi*(0:Q-1)'/Q;
                    coefficients = fft2(parent(y,y'))/Q^2;
                    ii = mod(n1(:)-n1(:).',Q)+1;
                    jj = mod(n2(:)-n2(:).',Q)+1;
                    G = coefficients(sub2ind([Q,Q],ii,jj));
                    operator = struct('Q',Q,'G',hermitian(G));
                    meanOperators{index} = operator;
                    counters.MeanFFTBuilds = counters.MeanFFTBuilds+1;
                end
                C = binding.C;
                if cfg.dimension==1
                    mass = real(mode.c(:)'*operator.G*mode.c(:));
                else
                    action = operator.G*C+C*operator.G.';
                    mass = real(sum(conj(C(:)).*action(:)));
                end
                numerator = sum(abs(mode.c(:)).^2.*binding.nu2(:));
                lambda0 = numerator/mass;
                change = abs(lambda0-previous);
                if change<=cfg.gramTolerance, passes=passes+1; else, passes=0; end
                rows(end+1,:) = {Q,mass,lambda0,change,passes,passes>=2}; %#ok<AGROW>
                masses(end+1) = mass; %#ok<AGROW>
                if passes>=2 || 2*Q>cfg.maxMaterialQ, break; end
                previous = lambda0;
                Q = 2*Q;
                index = index+1;
            end
            changes = abs(diff(masses));
            massScale = Inf;
            if ~isempty(changes)
                ids = max(1,numel(changes)-1):numel(changes);
                massScale = max(changes(ids))+100*eps(abs(mass));
            end
            scale0 = abs(lambda0)*massScale/mass+100*eps(abs(numerator))/mass;
            meanData = struct('mass',mass,'massScale',massScale,'numerator0',numerator, ...
                'lambda0',lambda0,'scale0',scale0,'Q',Q, ...
                'stable',passes>=2 && scale0<=cfg.gramTolerance);
            meanTrace = cell2table(rows,'VariableNames', ...
                {'Q','Mass','Lambda0','Change','ConsecutivePasses','Stable'});
            counters.MeanBindings = counters.MeanBindings+1;
        else
            counters.MeanHits = counters.MeanHits+1;
        end
        delta = fd_delta(binding.qx,h);
        if cfg.dimension==2, delta=delta+fd_delta(binding.qy,h); end
        increment = sum(abs(mode.c(:)).^2.*delta(:));
        signedChange = increment/meanData.mass;
        value = struct('lambda0',meanData.lambda0, ...
            'lambdaH',meanData.lambda0+signedChange,'signedFDChange',signedChange, ...
            'scale0',meanData.scale0,'scaleH',0,'stable',meanData.stable,'Q',meanData.Q);
        value.scaleH = abs(value.lambdaH)*meanData.massScale/meanData.mass ...
            +100*eps(abs(meanData.numerator0+increment))/meanData.mass;
    end

    function value = mean_trace()
        value = meanTrace;
    end

    function value = cache_stats()
        value = counters;
        names = fieldnames(binding.Stats);
        for j = 1:numel(names), value.(names{j})=binding.Stats.(names{j}); end
        value.GeometryEntries = geometry.Count;
        value.PairingEntries = binding.Masses.Count;
    end

    function plan = export_plan(h,s,L,centers)
        if isempty(meanData), mean_value(0); end
        plans = cell(numel(L)*size(centers,1)*3,1);
        index = 0;
        for c = 1:size(centers,1)
            for j = 1:numel(L)
                for step = [s,s/2,0]
                    index = index+1;
                    plans{index} = single_plan(h,step,L(j),centers(c,:));
                end
            end
        end
        plan = struct('Signature',signature,'MaterialData',data, ...
            'MaterialBoxes',{boxes},'Geometry',{plans},'MeanOperators',{meanOperators});
    end
end

function value = box_difference(a,b)
low = min(a.low,b.low);
high = max(a.high,b.high);
sz = high-low+1;
A = complex(zeros(sz)); B = A;
A(a.low(1)-low(1)+(1:size(a.coeff,1)),a.low(2)-low(2)+(1:size(a.coeff,2))) = a.coeff;
B(b.low(1)-low(1)+(1:size(b.coeff,1)),b.low(2)-low(2)+(1:size(b.coeff,2))) = b.coeff;
value = sum(abs(A(:)-B(:)));
end

function A = hermitian(A)
A = (A+A')/2;
end

function C = fft_linear(A,B)
sz = size(A)+size(B)-1;
p = 2.^nextpow2(sz);
C = ifft2(fft2(A,p(1),p(2)).*fft2(B,p(1),p(2)));
C = C(1:sz(1),1:sz(2));
end

function value = kernel(omega,L,center,s)
phase = exp(1i*omega*center);
if s==0
    value = phase.*sinc0(omega*L);
else
    count = 2*round(L/s);
    theta = omega*s;
    turns = round(theta/(2*pi));
    wrapped = theta-2*pi*turns;
    sign = 1-2*mod(turns*(count-1),2);
    value = phase.*sign.*sinc0(count*wrapped/2)./sinc0(wrapped/2);
end
end

function value = sinc0(x)
value = ones(size(x));
small = abs(x)<1e-4;
t = x(small).^2;
value(small) = 1+t.*(-1/6+t.*(1/120-t/5040));
value(~small) = sin(x(~small))./x(~small);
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
