function [ref, details] = build_reference(cfg)
% Independent 1D CAM/Pruefer reference; stability estimates are not error bounds.
% The parent density must be even under (y1,y2) -> (-y1,-y2).
r = cfg.reference;
[numerators, denominators] = continued_fraction_sequence(cfg.gamma, ...
    r.minDenominator, r.maxDenominator);
ns = numel(denominators);
assert(ns >= 6, ...
    'Only %d CAM convergents satisfy %d <= q <= %d; at least six are required.', ...
    ns, r.minDenominator, r.maxDenominator);
ng = numel(cfg.targets);

% Locate each principal gap once. All mass coefficients come from sampled FFTs.
M = 2^nextpow2(8*max(numerators(1), denominators(1)));
coarse = fft_edges(numerators(1), denominators(1), M, 2*M, cfg);
sampleFine = fft_edges(numerators(1), denominators(1), M, 4*M, cfg);
modeFine = fft_edges(numerators(1), denominators(1), 2*M, 8*M, cfg);
centers = mean(modeFine, 2);
modeSampleFine = fft_edges(numerators(1),denominators(1),2*M,16*M,cfg,centers);
maxFFTModeCount = 4*M;
if isfield(r,'maxFFTModeCount')
    maxFFTModeCount = r.maxFFTModeCount;
end
finalFFTModeCount = 2*M;
finalFFTMassGrid = 16*M;
modeHistory = [M,2*M];
gridHistory = [2*M,4*M,8*M,16*M];

values = zeros(ns, ng, 2);
crossCheckChange = zeros(ng, 2);
massGridChange = abs(modeFine-modeSampleFine);
modeCountChange = abs(sampleFine-modeSampleFine);
fftPrueferChange = zeros(ng,2);
firstBC = strings(ng,2);
sequenceRows = cell(0, 8);
checkRows = cell(0, 9);
edgeNames = ["Lower", "Upper"];
for j = 1:ns
    numerator = numerators(j);
    denominator = denominators(j);
    for g = 1:ng
        e = halfcell_edges(numerator, denominator, centers(g), cfg, r);
        values(j,g,:) = reshape(e.value,1,1,2);
        sequenceRows(end+1,:) = {numerator, denominator, ...
            numerator/denominator, g, e.value(1), e.value(2), ...
            e.bc(1), e.bc(2)}; %#ok<AGROW>
        if j == 1
            firstBC(g,:) = e.bc;
            for s = 1:2
                add_check("FFT mass grid", numerator, denominator, g, s, ...
                    coarse(g,s), sampleFine(g,s), "P/AP");
                add_check("FFT mode count", numerator, denominator, g, s, ...
                    sampleFine(g,s), modeFine(g,s), "P/AP");
                add_check("FFT versus Pruefer", numerator, denominator, g, s, ...
                    modeFine(g,s), e.value(s), e.bc(s));
                add_check(compose("FFT mass M=%d Q=%d -> %d",2*M,8*M,16*M), ...
                    numerator,denominator,g,s,modeFine(g,s),modeSampleFine(g,s),"P/AP");
                add_check(compose("FFT modes %d -> %d, refined mass",M,2*M), ...
                    numerator,denominator,g,s,sampleFine(g,s),modeSampleFine(g,s),"P/AP");
                add_check(compose("FFT-Pruefer at M=%d Q=%d",2*M,16*M), ...
                    numerator,denominator,g,s,modeSampleFine(g,s),e.value(s),e.bc(s));
                fftPrueferChange(g,s) = abs(modeSampleFine(g,s)-e.value(s));
                crossCheckChange(g,s) = max([massGridChange(g,s), ...
                    modeCountChange(g,s),fftPrueferChange(g,s)]);
            end
        end
    end
end

% Earlier coarse-grid discrepancies remain diagnostic. Acceptance uses the
% latest adjacent mode levels and independent ODE comparison at the same gap.
firstODE = reshape(values(1,:,:),ng,2);
latest = modeSampleFine;
while any(crossCheckChange(:) > r.targetTolerance) ...
        && 2*finalFFTModeCount <= maxFFTModeCount
    previousModeCount = finalFFTModeCount;
    finalFFTModeCount = 2*previousModeCount;
    sampled = fft_edges(numerators(1),denominators(1), ...
        finalFFTModeCount,2*finalFFTModeCount,cfg,centers);
    refined = fft_edges(numerators(1),denominators(1), ...
        finalFFTModeCount,4*finalFFTModeCount,cfg,centers);
    finalFFTMassGrid = 4*finalFFTModeCount;
    massGridChange = abs(sampled-refined);
    modeCountChange = abs(latest-refined);
    fftPrueferChange = abs(refined-firstODE);
    crossCheckChange = max(cat(3,massGridChange,modeCountChange, ...
        fftPrueferChange),[],3);
    for g = 1:ng
        for s = 1:2
            add_check(compose("FFT mass M=%d Q=%d -> %d",finalFFTModeCount, ...
                2*finalFFTModeCount,4*finalFFTModeCount), ...
                numerators(1),denominators(1),g,s,sampled(g,s),refined(g,s),"P/AP");
            add_check(compose("FFT modes %d -> %d",previousModeCount,finalFFTModeCount), ...
                numerators(1),denominators(1),g,s,latest(g,s),refined(g,s),"P/AP");
            add_check(compose("FFT-Pruefer at M=%d",finalFFTModeCount), ...
                numerators(1),denominators(1),g,s,refined(g,s),firstODE(g,s),firstBC(g,s));
        end
    end
    latest = refined;
    modeHistory(end+1) = finalFFTModeCount; %#ok<AGROW>
    gridHistory = unique([gridHistory,2*finalFFTModeCount,4*finalFFTModeCount],'stable');
end

% Tighten the final rational problem independently of extrapolation.
tight = r;
tight.odeTol = r.tightTol;
tight.maxStep = r.maxStep/2;
tight.rootTol = r.rootTol/4;
odeChange = zeros(ng, 2);
for g = 1:ng
    e = halfcell_edges(numerators(end), denominators(end), centers(g), cfg, tight);
    for s = 1:2
        odeChange(g,s) = abs(e.value(s)-values(end,g,s));
        add_check("Pruefer tolerance", numerators(end), denominators(end), g, s, ...
            values(end,g,s), e.value(s), e.bc(s));
    end
end

ratios = numerators./denominators;
fitRows = cell(0, 7);
refRows = cell(0, 6);
stabilityRows = cell(0, 14);
for g = 1:ng
    for s = 1:2
        y = reshape(values(:,g,s),[],1);
        fixedTail = ns-5:ns;
        reference = fit_at(ratios(fixedTail), y(fixedTail), ...
            2, cfg.gamma, cfg.gamma);
        estimates = [];
        quadratic = [];
        for count = r.fitLengths(:).'
            ids = ns-count+1:ns;
            for degree = 1:2
                estimate = fit_at(ratios(ids), y(ids), degree, cfg.gamma, cfg.gamma);
                methods = ["Linear", "Quadratic"];
                fitRows(end+1,:) = {g, edgeNames(s), methods(degree), ...
                    count, degree, estimate, cfg.gamma}; %#ok<AGROW>
                estimates(end+1) = estimate; %#ok<AGROW>
                if degree == 2
                    quadratic(end+1) = estimate; %#ok<AGROW>
                end
            end
        end

        % Hold out the largest denominator before predicting that rational edge.
        predictionCount = min(6,ns-1);
        heldOutIds = ns-predictionCount:ns-1;
        prediction = fit_at(ratios(heldOutIds), y(heldOutIds), ...
            2, cfg.gamma, ratios(end));
        predictionError = abs(prediction-y(end));
        fitRows(end+1,:) = {g, edgeNames(s), "Largest q held out", ...
            predictionCount, 2, prediction, ratios(end)}; %#ok<AGROW>
        add_check("Held-out prediction", numerators(end), denominators(end), ...
            g, s, y(end), prediction, "");

        % The unextrapolated tail mean is diagnostic only.
        fitRows(end+1,:) = {g, edgeNames(s), "Tail constant diagnostic", ...
            3, 0, mean(y(end-2:end)), NaN}; %#ok<AGROW>
        fitSpread = max(abs(estimates-reference));
        quadraticSpread = max(abs(quadratic-reference));
        resolution = max(fitSpread,predictionError) + odeChange(g,s) ...
            + r.rootTol + 10*eps(abs(reference));
        crossCheckOK = crossCheckChange(g,s) <= r.targetTolerance;
        stable = quadraticSpread <= r.targetTolerance ...
            && predictionError <= r.targetTolerance ...
            && odeChange(g,s) <= r.targetTolerance ...
            && resolution <= r.targetTolerance && crossCheckOK;
        refRows(end+1,:) = {g,edgeNames(s),reference,resolution,stable,crossCheckOK}; %#ok<AGROW>
        stabilityRows(end+1,:) = {g,edgeNames(s),quadraticSpread, ...
            fitSpread,predictionError,odeChange(g,s),resolution,stable, ...
            crossCheckChange(g,s),crossCheckOK,finalFFTModeCount, ...
            massGridChange(g,s),modeCountChange(g,s),fftPrueferChange(g,s)}; %#ok<AGROW>
    end
end

ref = cell2table(refRows,'VariableNames', ...
    {'Gap','Edge','Value','EmpiricalResolution','Stable','CrossCheckOK'});
details.sequence = cell2table(sequenceRows,'VariableNames', ...
    {'p','q','Gamma','Gap','Lower','Upper','LowerBC','UpperBC'});
details.fits = cell2table(fitRows,'VariableNames', ...
    {'Gap','Edge','Method','Points','Degree','Value','EvaluationGamma'});
details.checks = cell2table(checkRows,'VariableNames', ...
    {'Stage','p','q','Gap','Edge','BaseValue','CheckValue','Change','BC'});
details.stability = cell2table(stabilityRows,'VariableNames', ...
    {'Gap','Edge','QuadraticSpread','FitSpread','PredictionError', ...
    'ODEChange','EmpiricalResolution','Stable','CrossCheckChange','CrossCheckOK', ...
    'FFTModeCount','MassGridChange','ModeCountChange','FFTPrueferChange'});
details.referenceStable = all(ref.Stable);
details.targetTolerance = r.targetTolerance;
details.centers = centers;
details.targets = cfg.targets;
details.firstCellModes = modeHistory;
details.firstCellMassGrids = gridHistory;
details.finalFFTModeCount = finalFFTModeCount;
details.finalFFTMassGrid = finalFFTMassGrid;
details.maxFFTModeCount = maxFFTModeCount;

    function add_check(stage, numerator, denominator, gap, side, a, b, bc)
        checkRows(end+1,:) = {stage,numerator,denominator,gap, ...
            edgeNames(side),a,b,abs(a-b),bc};
    end
end

function [numerators,denominators] = continued_fraction_sequence(gamma,minQ,maxQ)
numerators = [];
denominators = [];
previousNumerator = 0;
currentNumerator = 1;
previousDenominator = 1;
currentDenominator = 0;
tail = gamma;
while true
    integer = floor(tail);
    numerator = integer*currentNumerator+previousNumerator;
    denominator = integer*currentDenominator+previousDenominator;
    if denominator > maxQ
        break;
    end
    if denominator >= minQ
        numerators(end+1,1) = numerator; %#ok<AGROW>
        denominators(end+1,1) = denominator; %#ok<AGROW>
    end
    previousNumerator = currentNumerator;
    currentNumerator = numerator;
    previousDenominator = currentDenominator;
    currentDenominator = denominator;
    fraction = tail-integer;
    if fraction == 0
        break;
    end
    tail = 1/fraction;
end
end

function value = fit_at(ratios,y,degree,gamma,evaluationGamma)
% Scale the frequency error before fitting powers of it.
x = ratios-gamma;
scale = max(abs(x));
coefficient = polyfit(x/scale,y,degree);
value = polyval(coefficient,(evaluationGamma-gamma)/scale);
end

function edges = fft_edges(numerator,denominator,M,Q,cfg,centers)
% The physical period is 2*pi*denominator/cfg.p(1).
if nargin < 6, centers = []; end
y = 2*pi*(0:Q-1)'/Q;
epsilon = cfg.parent(denominator*y,numerator*y);
ehat = fft(epsilon)/Q;
n = (-M/2:M/2-1)';
B = ehat(mod(n-n.',Q)+1);
B = (B+B')/2;
lambda = zeros(2*M,1);
for bc = 0:1
    K = diag((cfg.p(1)*(n+bc/2)/denominator).^2);
    lambda(bc*M+(1:M)) = real(eig(K,B,'chol'));
end
lambda = sort(lambda);
gaps = [lambda(2:2:end-1),lambda(3:2:end)];
middle = mean(gaps,2);
width = diff(gaps,1,2);
edges = zeros(numel(cfg.targets),2);
for g = 1:numel(cfg.targets)
    if isempty(centers)
        selected = find(middle > 0.65*cfg.targets(g) ...
            & middle < 1.5*cfg.targets(g));
        assert(~isempty(selected),'No gap candidates near target %d.',g);
        [~,j] = max(width(selected));
        edges(g,:) = gaps(selected(j),:);
    else
        j = find(lambda < centers(g),1,'last');
        assert(~isempty(j) && j < numel(lambda) && mod(j,2) == 0, ...
            'Fixed gap center %.10g lies in a band at Fourier size %d.',centers(g),M);
        edges(g,:) = [lambda(j),lambda(j+1)];
    end
    assert(diff(edges(g,:)) > 100*eps(cfg.targets(g)), ...
        'No resolved open gap near target %d.',g);
end
end

function out = halfcell_edges(numerator,denominator,center,cfg,r)
% Even density: periodic endpoints are DD/NN; antiperiodic endpoints are DN/ND.
L = pi*denominator/cfg.p(1);
ratio = numerator/denominator;
% A positive Pruefer scale changes conditioning, not the eigenvalues.
scale = sqrt(center*(cfg.epsilonMin+cfg.epsilonMax)/2);
opts = odeset('RelTol',r.odeTol,'AbsTol',r.odeTol,'MaxStep',r.maxStep);
roots = zeros(2,2);
counts = zeros(2,1);
names = strings(2,2);
boundaryNames = 'DN';
for start = 1:2
    initial = (start-1)*pi/2;
    index = floor(terminal(center,initial)/(pi/2));
    counts(start) = index;
    for side = 1:2
        target = (index+side-1)*pi/2;
        wavenumber = (target-initial)/L;
        if wavenumber == 0
            roots(start,side) = 0;
        else
            bracket = wavenumber^2./[cfg.epsilonMax,cfg.epsilonMin];
            roots(start,side) = fzero(@(lambda) terminal(lambda,initial)-target, ...
                bracket,optimset('TolX',r.rootTol,'Display','off'));
        end
        names(start,side) = string(boundaryNames(start)) ...
            + string(boundaryNames(1+mod(index+side-1,2)));
    end
end
assert(mod(sum(counts),2) == 0, ...
    'Gap center %.10g lies in a band for p/q=%d/%d.',center,numerator,denominator);
[out.value(1),il] = max(roots(:,1));
[out.value(2),ir] = min(roots(:,2));
out.bc = [names(il,1),names(ir,2)];
assert(out.value(1) < center && center < out.value(2), ...
    'The computed endpoints do not enclose gap center %.10g.',center);

    function angle = terminal(lambda,initial)
        rhs = @(x,theta) scale*cos(theta).^2 + lambda/scale ...
            *cfg.parent(cfg.p(1)*x,cfg.p(1)*ratio*x).*sin(theta).^2;
        breaks = unique([0:64:L,L]);
        phase = initial;
        turns = 0;
        for b = 1:numel(breaks)-1
            [~,theta] = ode113(rhs,breaks(b:b+1),phase,opts);
            cycles = floor(theta(end)/pi);
            phase = theta(end)-cycles*pi;
            turns = turns+cycles;
        end
        angle = turns*pi+phase;
    end
end
