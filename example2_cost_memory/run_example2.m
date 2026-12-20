function run_example2(profile,dimensions)
% Fresh, paired PM solves and complete physical-space RQ postprocessing.
if nargin==0, profile='full'; end
if nargin<2, dimensions=1:2; end
profile=validatestring(profile,{'pilot','full'});
validateattributes(dimensions,{'numeric'},{'vector','integer','>=',1,'<=',2});
here=fileparts(mfilename('fullpath'));
for dimension=dimensions(:).'
    cfg=e3_two_method_config(dimension);
    if strcmp(profile,'pilot')
        for N=cfg.Ngrid(1:2)
            [mode,core]=solve_mode(N,cfg);
            fprintf('%dD N=%d lambda=%.16g residual=%.2e tracking=%.4f time=%.3f\n', ...
                dimension,N,mode.lambda,mode.algebraicResidual,mode.trackingScore,core.Total);
        end
        continue;
    end
    if ~isfile(cfg.referenceFile)
        fprintf('Computing the B1 upper reference before timing.\n');
        validate_cost_reference('full');
    end
    reference=readtable(cfg.referenceFile);
    reference=reference(reference.Gap==1 & string(reference.Edge)=="Upper",:);
    assert(logical(reference.Stable),'The high-accuracy reference checks must pass.');
    folder=fullfile(here,'results',sprintf('%dd',dimension));
    resultDir=folder;
    detailDir=fullfile(folder,'diagnostics');
    if ~isfolder(resultDir), mkdir(resultDir); end
    if ~isfolder(detailDir), mkdir(detailDir); end
    writetable(reference,fullfile(detailDir,'reference.csv'));
    save(fullfile(detailDir,'settings.mat'),'cfg');
    % Warmup and the reference-assisted search are outside per-case timings.
    [warm,~]=solve_mode(min(cfg.Ngrid),cfg);
    e3_rq(warm,cfg,1e-4); clear warm;
    eligible=false(numel(cfg.Ngrid),numel(cfg.tolerances));
    scout=cell(numel(cfg.Ngrid),6);
    for j=1:numel(cfg.Ngrid)
        N=cfg.Ngrid(j);
        fprintf('%dD scout N=%d: computing %d smallest eigenpairs...\n', ...
            dimension,N,cfg.eigsCounts(j));
        [mode,~]=solve_mode(N,cfg);
        field=e3_field(mode,cfg); meanRQ=field.mean(0);
        difference=abs(meanRQ.lambda0-reference.Value);
        budget=cfg.budgetWindow+cfg.budgetFD+cfg.budgetSampling+cfg.budgetMaterial;
        eligible(j,:)=difference<=cfg.tolerances*(1+budget) ...
            +reference.EmpiricalResolution+meanRQ.scale0;
        scout(j,:)={N,mode.lambda,meanRQ.lambda0,difference, ...
            mode.algebraicResidual,mode.trackingScore};
        clear field;
    end
    scout=cell2table(scout,'VariableNames',{'N','PM','MeanRQ','RQReferenceDifference', ...
        'AlgebraicResidual','Tracking'});
    writetable(scout,fullfile(detailDir,'scout.csv'));
    rows=cell(0,27);
    for j=1:numel(cfg.Ngrid)
        N=cfg.Ngrid(j);
        for repeat=1:cfg.repetitions(j)
            [mode,core]=solve_mode(N,cfg);
            valid=mode.algebraicResidual<=cfg.solveTolerance ...
                && mode.trackingScore>=cfg.trackingTolerance;
            for ti=1:numel(cfg.tolerances)
                tau=cfg.tolerances(ti);
                rows(end+1,:)=row_for("PM",[],tau); %#ok<AGROW>
                if ~eligible(j,ti), continue; end
                clock=tic; post=e3_rq(mode,cfg,tau); post.Total=toc(clock);
                rows(end+1,:)=row_for("RealRQ_Gram",post,tau); %#ok<AGROW>
                fprintf('%dD N=%d repeat=%d target=%.0e PM=%.3fs RQ-total=%.3fs scale=%.2e supported=%d\n', ...
                    dimension,N,repeat,tau,core.Total,core.Total+post.Total,post.PostScale,post.Supported);
            end
            raw=cell2table(rows,'VariableNames',{'Dimension','N','DoF','Method','Tau', ...
                'Repeat','Lambda','Error','ReferenceScale','PostScale','ValidationError', ...
                'Valid','Reached','CoreSeconds','PostSeconds','TotalSeconds', ...
                'AlgebraicResidual','Tracking','L','s','h','SamplingScale','FDScale', ...
                'WindowScale','MaterialScale','SolverFlag','EigenpairsComputed'});
            writetable(raw,fullfile(detailDir,'raw_runs.csv'));
            e3_two_method_report(raw,cfg,resultDir);
        end
    end
end

    function row=row_for(method,post,tau)
        lambda=mode.lambda; cost=0; scale=0;
        L=NaN; s=NaN; h=NaN; parts=zeros(1,4); supported=true;
        if ~isempty(post)
            lambda=post.lambda; cost=post.Total; scale=post.PostScale;
            L=post.L; s=post.s; h=post.h; supported=post.Supported;
            parts=[post.SamplingScale,post.FDScale,post.WindowScale,post.MaterialScale];
        end
        error=abs(lambda-reference.Value);
        validation=error+reference.EmpiricalResolution+scale;
        flag=0; if isfield(mode,'solverFlag'), flag=mode.solverFlag; end
        row={dimension,N,numel(mode.c),method,tau,repeat,lambda,error, ...
            reference.EmpiricalResolution,scale,validation,valid && supported, ...
            valid && supported && validation<=tau,core.Total,cost,core.Total+cost, ...
            mode.algebraicResidual,mode.trackingScore,L,s,h,parts(1),parts(2),parts(3),parts(4),flag, ...
            mode.selectionCandidates};
    end
end

function [mode,core]=solve_mode(N,cfg)
clock=tic;
local=cfg; local.Ngrid=N;
[anchor,preparation]=e3_prepare_anchors(local);
[mode,core]=e3_projection_iterative(N,cfg,anchor{1});
core.Setup=core.Setup+preparation.Seconds(1);
core.Total=toc(clock);
end
