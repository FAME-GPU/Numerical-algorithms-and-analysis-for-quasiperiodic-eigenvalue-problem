function run_phase_scan_1d(N,phaseCount)
% Compute the dense B1 upper scan using the zero-phase branch at this N.
if nargin<1, N=7; end
if nargin<2, phaseCount=161; end
cfg=phase_remote_config();
saved=load(fullfile(cfg.checkpoints,sprintf('zero_d1_g1_N%03d.mat',N)),'solutions');
base=saved.solutions(strcmp({saved.solutions.Branch},'B1Upper'));
original=readtable(fullfile(cfg.results,'phase_data.csv'),'TextType','string');
names=original.Properties.VariableNames;
n=(-N:N-1)'; [~,n2]=ndgrid(n,n);
rows=cell(phaseCount+1,numel(names)); fields=cell(phaseCount+1,1);
for j=1:phaseCount+1
    phi=2*pi*(j-1)/phaseCount;
    anchor=base; anchor.c=base.c.*exp(1i*n2(:)*phi);
    mode=phase_eigensolve(1,N,[0;.5],phi,anchor,cfg);
    assert(mode.accepted,'Phase scan failed its convergence or branch criterion.');
    timer=tic; post=phase_rq(mode,phi,cfg);
    rows(j,:)={1,N,string(mode.Branch),j,phi,mode.lambda,post.RealRQ, ...
        mode.trackingScore,mode.algebraicResidual,post.EvaluationScale, ...
        post.SamplingScale,post.FDScale,post.FDChange,post.MaterialScale, ...
        post.RoundoffScale,post.MeanDistance,mode.eigenpairsComputed, ...
        mode.solverFlag,mode.solveSeconds+toc(timer),mode.solverResidualScale, ...
        mode.clusterSize,mode.clusterRejected,post.ContinuousRQ,post.MeanRQ, ...
        phaseCount,j<=phaseCount,mode.candidateClusterSize, ...
        mode.candidateClusterWidth,mode.candidateClusterResidual};
    fields{j}=mode.c;
    scanT=cell2table(rows(1:j,:),'VariableNames',names);
    save(fullfile(cfg.results,sprintf('phase_scan_1d_N%d.mat',N)), ...
        'scanT','fields','cfg','-v7');
    fprintf('1D N=%d phase %d/%d saved.\n',N,j,phaseCount+1);
end
write_precise(scanT,fullfile(cfg.results,sprintf('phase_scan_1d_N%d.csv',N)));
end

function write_precise(T,file)
columns=cell(1,width(T));
for j=1:width(T)
    value=T.(T.Properties.VariableNames{j});
    if isnumeric(value) || islogical(value)
        columns{j}=compose('%.17g',double(value));
    else
        columns{j}=string(value);
    end
end
lines=[join(string(T.Properties.VariableNames),',');join([columns{:}],',',2)];
writelines(lines,file);
end
