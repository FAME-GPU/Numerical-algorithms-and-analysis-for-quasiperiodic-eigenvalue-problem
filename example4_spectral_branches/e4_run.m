function e4_run(cfg,here)
% Preserve the original band example; change only the RQ postprocessing.
rng(cfg.seed);
output = fullfile(here,'results');
diagnostics = fullfile(here,'diagnostics');
if ~isfolder(output), mkdir(output); end
if ~isfolder(diagnostics), mkdir(diagnostics); end
checkpoint = fullfile(diagnostics,'checkpoint.mat');
signature = sprintf('real-rq-gamma-schur-v2|%s|%s', ...
    func2str(cfg.material),jsonencode(rmfield(cfg,'material')));
if isfile(checkpoint)
    saved = load(checkpoint,'state','signature');
    assert(strcmp(saved.signature,signature),'The checkpoint belongs to a different configuration.');
    state = saved.state;
else
    state.superDone = 0;
    state.projectionDone = 0;
    state.superLambda = nan(cfg.super.bands,cfg.super.numK);
    state.superResidual = nan(size(state.superLambda));
    state.pm = nan(cfg.projection.bands,cfg.projection.numK);
    state.real = nan(size(state.pm));
    state.amplitude = nan(size(state.pm));
    state.imaginary = nan(size(state.pm));
    state.mass = nan(size(state.pm));
    state.algebraicResidual = nan(size(state.pm));
    state.residualPM = nan(size(state.pm));
    state.residualReal = nan(size(state.pm));
    state.actualK = nan(cfg.projection.numK,cfg.dimension);
    state.secondsSuper = zeros(cfg.super.numK,1);
    state.secondsProjection = zeros(cfg.projection.numK,1);
    state.secondsPost = zeros(cfg.projection.numK,1);
    state.secondsGeometry = 0;
    state.checks = struct([]);
end

grid = cfg.super.grid;
axisValues = (0:grid-1)'*cfg.super.period/grid;
points = e4_grid(axisValues,cfg.dimension);
material = cfg.material(points*cfg.super.P.');
shape = grid*ones(1,cfg.dimension);
if cfg.dimension==1, shape=[grid,1]; end
material = reshape(material,shape);
frequencies = [0:grid/2-1,-grid/2:-1]'*2*pi/cfg.super.period;
reciprocal = e4_grid(frequencies,cfg.dimension);
kSuper = linspace(0,cfg.super.kMax,cfg.super.numK);
for ik=state.superDone+1:cfg.super.numK
    clock = tic;
    k = zeros(1,cfg.dimension);
    k(1) = kSuper(ik);
    [~,lambda,residual] = e4_solve(material,reciprocal+k,cfg.super.bands);
    state.superLambda(:,ik) = lambda;
    state.superResidual(:,ik) = residual.';
    state.secondsSuper(ik) = toc(clock);
    state.superDone = ik;
    save(checkpoint,'state','cfg','signature','-v7.3');
    fprintf('%s supercell %3d/%3d: %.2f s\n', ...
        cfg.name,ik,cfg.super.numK,state.secondsSuper(ik));
end

grid = cfg.projection.grid;
axisValues = (0:grid-1)'*2*pi/grid;
points = e4_grid(axisValues,cfg.parentDimension);
shape = grid*ones(1,cfg.parentDimension);
material = reshape(cfg.material(points),shape);
frequencies = [0:grid/2-1,-grid/2:-1]';
reciprocal = e4_grid(frequencies,cfg.parentDimension)*cfg.P;
kProjection = linspace(0,cfg.projection.kMax,cfg.projection.numK);
if state.projectionDone<cfg.projection.numK
    clock = tic;
    geometry = e4_reconstruct(reciprocal,cfg);
    secondsGeometry = toc(clock);
    state.secondsGeometry = state.secondsGeometry+secondsGeometry;
    fprintf('%s shared Fourier reconstruction: %.2f s\n',cfg.name,secondsGeometry);
end
for ik=state.projectionDone+1:cfg.projection.numK
    clock = tic;
    k = zeros(1,cfg.dimension);
    k(1) = kProjection(ik);
    q = reciprocal+k;
    % The mass grid has parentDimension axes, while q is physical-dimensional.
    [V,lambda,residual] = e4_solve(material,q,cfg.projection.bands);
    state.secondsProjection(ik) = toc(clock);
    clock = tic;
    physical = e4_physical(V,q,cfg,geometry);
    state.pm(:,ik) = lambda;
    state.real(:,ik) = physical.real;
    state.amplitude(:,ik) = physical.amplitude;
    state.imaginary(:,ik) = physical.imaginary;
    state.mass(:,ik) = physical.mass;
    state.algebraicResidual(:,ik) = residual.';
    state.residualReal(:,ik) = physical.residualReal;
    state.residualPM(:,ik) = sqrt(sum(abs(physical.f ...
        -physical.epsilon.*physical.u.*lambda.').^2 ...
        ./physical.epsilon,1)./physical.mass.').';
    if ismember(ik,unique([1,ceil(cfg.projection.numK/2),cfg.projection.numK]))
        check = e4_crosscheck(V,q,cfg,physical);
        check.kIndex = ik;
        if isempty(state.checks), state.checks=check; ...
        else, state.checks(end+1)=check; end
    end
    state.actualK(ik,:) = k;
    state.secondsPost(ik) = toc(clock);
    state.projectionDone = ik;
    save(checkpoint,'state','cfg','signature','-v7.3');
    fprintf('%s projection %3d/%3d: eig %.2f s, RQ %.2f s\n', ...
        cfg.name,ik,cfg.projection.numK, ...
        state.secondsProjection(ik),state.secondsPost(ik));
end
e4_report(state,cfg,kSuper,kProjection,output,diagnostics);
end
