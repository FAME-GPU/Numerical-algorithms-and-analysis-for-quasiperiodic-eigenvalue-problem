function run_data_2d(Nvalues)
% Full 4D PM solves and the real FD-RQ on three translated physical windows.
here=fileparts(mfilename('fullpath'));
cfg=qp2_config(); cfg.gramData=qp2_gram_data(cfg);
if nargin>0, cfg.N=sort(unique(Nvalues(:)')); end
validateattributes(cfg.N,{'numeric'},{'integer','positive','nonempty'});
resultDir=fullfile(here,'computed');
detailDir=fullfile(here,'generated','2d');
if ~isfolder(resultDir), mkdir(resultDir); end
if ~isfolder(detailDir), mkdir(detailDir); end
referenceFile=example1_reference_file('reference.csv');
fprintf('2D reference input: %s\n',referenceFile);
refs=readtable(referenceFile,'TextType','string');
% The two copies of the 1D mode give the same reference for each product branch.
refs.SourceGap=refs.Gap;
refs.Side=1+double(refs.Edge=="Upper");
refs.State="B"+string(refs.Gap)+"-"+refs.Edge;
assert(height(refs)==4 && numel(unique(refs.State))==4,'Expected four product branches.');
accuracy=table(); windows=table(); checks=table();
anchors=cell(1,2);
for N=sort(cfg.N,'descend')
    for group=1:2
        rr=refs(refs.SourceGap==group,:);
        k=cfg.kPair(:,group);
        pm1=fft_projection(N,k,2*N,cfg.oneD);
        onePM=select_edge_modes(pm1,mean(rr.Value),cfg.oneD.targets(group), ...
            cfg.axis(group),anchors{group},isempty(anchors{group}));
        fprintf('N=%d, B%d: full %d-dimensional PM solve...\n',N,group,(2*N)^4);
        clock=tic; out=qp2_projection(N,[k;k],2*N,cfg);
        modes=struct([]);
        for side=1:2
            selected=qp2_select(out,kron(onePM(side).c,onePM(side).c),cfg);
            if isempty(modes), modes=selected; else, modes(side)=selected; end
        end
        fprintf('  PM completed in %.2f s.\n',toc(clock)); clear out;
        anchors{group}=onePM;
        for side=1:2
            ref=rr(rr.Side==side,:); mode=modes(side);
            save(fullfile(detailDir,sprintf('mode_N%d_%s.mat',N,ref.State)),'mode');
            [w,check]=three_windows(mode,ref,cfg);
            w.N=repmat(N,height(w),1); w.State=repmat(ref.State,height(w),1);
            check.N=N; check.State=ref.State;
            pmError=abs(mode.lambda-ref.Value); rqError=abs(w.RealRQ(1)-ref.Value);
            a=table(N,ref.State,mode.lambda,w.RealRQ(1),ref.Value,pmError,rqError, ...
                'VariableNames',{'N','State','PM','RealRQ','Reference','PMError','RealError'});
            accuracy=[accuracy;a]; windows=[windows;w]; checks=[checks;struct2table(check)]; %#ok<AGROW>
            writetable(sortrows(accuracy,{'State','N'}),fullfile(resultDir,'accuracy_2d.csv'));
            writetable(sortrows(windows,{'State','N','Window'}),fullfile(resultDir,'window_values_2d.csv'));
            writetable(sortrows(checks,{'State','N'}),fullfile(resultDir,'window_summary_2d.csv'));
            fprintf('  %s: PM %.3e; RQ %.3e; three-window spread %.3e (L=%g).\n', ...
                ref.State,pmError,rqError,check.MaxWindowDifference,check.L);
        end
    end
end
end

function [rows,check]=three_windows(mode,ref,cfg)
pmError=abs(mode.lambda-ref.Value);
target=min(1e-9,0.01*max(pmError,ref.EmpiricalResolution));
fdTarget=min(1e-12,0.001*max(pmError,ref.EmpiricalResolution));
s=1/64;
base=qp2_gram_window(mode,0,s,2^16,[0,0],cfg);
h=min(1e-3,0.8*sqrt(fdTarget/base.fdCoefficient));
[meanRef,~]=qp2_mean(mode,h,cfg);
passes=0;
for level=16:28
    L=2^level;
    centers=[0,0;3*L+sqrt(2),0;0,3*cfg.aspect*L+sqrt(3)];
    rows=table();
    for j=1:3
        q=qp2_gram_window(mode,h,s,L,centers(j,:),cfg);
        fine=qp2_gram_window(mode,h,s/2,L,centers(j,:),cfg);
        integral=qp2_gram_window(mode,h,0,L,centers(j,:),cfg);
        t=table(j,L,centers(j,1),centers(j,2),h,s,q.real,q.real0, ...
            abs(q.real-fine.real),abs(q.real-integral.real),q.fdBound,q.gramScale, ...
            abs(q.real-meanRef.lambdaH),q.gramStable, ...
            'VariableNames',{'Window','L','Center1','Center2','h','s','RealRQ','RealRQ0', ...
            'SamplingChange','QuadratureChange','FDBound','GramScale','MeanDistance','GramStable'});
        rows=[rows;t]; %#ok<AGROW>
    end
    spread=max(rows.RealRQ)-min(rows.RealRQ);
    sampleScale=max(max(rows.SamplingChange,rows.QuadratureChange)+2*rows.GramScale);
    good=spread<=target && max(rows.MeanDistance)<=target ...
        && sampleScale<=min(1e-12,0.1*target) ...
        && max(rows.FDBound)<=fdTarget && all(rows.GramStable) && meanRef.stable;
    if good, passes=passes+1; else, passes=0; end
    if passes>=2, break; end
end
direct=qp2_window(mode,h,s,4,[0,0],[],cfg);
gram=qp2_gram_window(mode,h,s,4,[0,0],cfg);
check=struct('L',L,'h',h,'s',s,'WindowCount',3,'MaxWindowDifference',spread, ...
    'MaxMeanDistance',max(rows.MeanDistance),'MaxSamplingScale',sampleScale, ...
    'MaxFDBound',max(rows.FDBound),'DirectGramDifference',abs(direct.real-gram.real), ...
    'WindowTarget',target,'FDTarget',fdTarget,'WindowStable',passes>=2, ...
    'PMMatrixResidual',mode.algebraicResidual,'FineReferenceScale',ref.EmpiricalResolution);
end
