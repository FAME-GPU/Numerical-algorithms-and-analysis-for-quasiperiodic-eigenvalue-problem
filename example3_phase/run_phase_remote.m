function run_phase_remote(dimension)
% Remote computation. Run with 1 or 2, or omit the argument for both.
cfg=phase_remote_config();
if nargin==0, dimension=[1,2]; end
for folder=[string(cfg.results),string(cfg.checkpoints)]
    if ~isfolder(folder), mkdir(folder); end
end
signature=run_signature(cfg);
save(fullfile(cfg.results,'run_config.mat'),'cfg');
write_parameters(cfg);
collected=collect_data(cfg,signature);
write_data(collected,cfg);
for d=dimension
    if d==1
        groups=[1,2]; rangeN=cfg.rangeN1; scanN=cfg.scanN1;
    else
        groups=1; rangeN=cfg.rangeN2; scanN=cfg.scanN2;
    end
    for group=groups
        if d==1 && group==2, lastN=max(rangeN); else, lastN=max([rangeN,scanN]); end
        previous=[];
        for N=2:lastN
            zeroFile=fullfile(cfg.checkpoints,sprintf('zero_d%d_g%d_N%03d.mat',d,group,N));
            if ready(zeroFile,signature)
                data=load(zeroFile,'solutions'); base=data.solutions;
            else
                if isempty(previous), anchors=initial_seeds(d,group);
                else, anchors=enlarge(previous,N,d); end
                k=bloch_vector(d,group);
                modes=phase_eigensolve(d,N,k,0,anchors,cfg);
                base=compact_modes(modes); complete=all([modes.accepted]);
                checkpoint(zeroFile,table(),base,[],signature,complete);
                require_match(complete,zeroFile);
            end
            previous=base;
            isRange=ismember(N,rangeN); isScan=ismember(N,scanN) && group==1;
            if ~(isRange || isScan), continue; end
            selected=1:numel(base);
            if ~isRange
                if d==1, selected=find(strcmp({base.Branch},'B1Upper'));
                else, selected=find(strcmp({base.Branch},'B')); end
            end
            phaseCount=cfg.phaseCount;
                % Keep the same 37-phase grid for every range point.
                % run_phase_scan_1d separately computes the dense N=7 scan.
                if isScan && ~isRange && d==1, phaseCount=cfg.scanPhaseCount1; end
                if isScan && ~isRange && d==2, phaseCount=cfg.scanPhaseCount2; end
            for j=1:phaseCount+1
                file=fullfile(cfg.checkpoints,sprintf('phase_d%d_g%d_N%03d_p%03d.mat',d,group,N,j));
                if ready(file,signature), continue; end
                phi=2*pi*(j-1)/phaseCount;
                if j==1
                    modes=restore_modes(base(selected),d,N,bloch_vector(d,group),cfg);
                else
                    anchors=translate(base(selected),phi,d);
                    modes=phase_eigensolve(d,N,bloch_vector(d,group),phi,anchors,cfg);
                end
                complete=all([modes.accepted]);
                if ~complete
                    checkpoint(file,table(),compact_modes(modes),[],signature,false);
                    write_data(collected,cfg); require_match(false,file);
                end
                rows=cell(numel(modes),29); posts=[];
                timer=tic;
                for side=1:numel(modes)
                    mode=modes(side);
                    post=phase_rq(mode,phi,cfg);
                    if side==1, posts=repmat(post,1,numel(modes)); end
                    posts(side)=post;
                    rows(side,:)={d,N,string(mode.Branch),j,phi,mode.lambda,post.RealRQ, ...
                        mode.trackingScore,mode.algebraicResidual,post.EvaluationScale, ...
                        post.SamplingScale,post.FDScale,post.FDChange,post.MaterialScale, ...
                        post.RoundoffScale,post.MeanDistance,mode.eigenpairsComputed, ...
                        mode.solverFlag,mode.solveSeconds+toc(timer),mode.solverResidualScale, ...
                        mode.clusterSize,mode.clusterRejected,post.ContinuousRQ,post.MeanRQ, ...
                        phaseCount,j<=phaseCount,mode.candidateClusterSize, ...
                        mode.candidateClusterWidth,mode.candidateClusterResidual};
                end
                rows=cell2table(rows,'VariableNames',column_names());
                checkpoint(file,rows,compact_modes(modes),posts,signature,true);
                if isempty(collected), collected=rows; else, collected=[collected;rows]; end %#ok<AGROW>
                write_data(collected,cfg);
                message=sprintf('d=%d group=%d N=%d phase=%d/%d saved; min tracking %.6f.', ...
                    d,group,N,j,phaseCount+1,min([modes.trackingScore]));
                fprintf('%s\n',message);
                fid=fopen(fullfile(cfg.results,sprintf('progress_d%d.log',d)),'a');
                fprintf(fid,'%s\n',message); fclose(fid);
            end
        end
    end
end
write_data(collected,cfg);
fprintf('Data saved in %s\nUse plot_example3 to plot the completed results.\n',cfg.results);
end

function names=column_names()
names={'Dimension','N','Branch','PhaseIndex','Phi','PM','RealRQ','Tracking', ...
    'AlgebraicResidual','EvaluationScale','SamplingScale','FDScale','FDChange', ...
    'MaterialScale','RoundoffScale','MeanDistance','EigenpairsComputed','SolverFlag', ...
    'Seconds','SolverResidualScale','ClusterSize','ClusterRejected','ContinuousRQ','MeanRQ', ...
    'PhaseCount','Included','CandidateClusterSize','CandidateClusterWidth','CandidateClusterResidual'};
end

function signature=run_signature(cfg)
names={'model','rangeN1','rangeN2','scanN1','scanN2', ...
    'phaseCount','scanPhaseCount1','scanPhaseCount2','p','R','aspect','L','spacing','fdStep', ...
    'materialTolerance','materialQ0','eigsTolerance','maxIterations', ...
    'minTracking','residualTolerance','clusterTolerance'};
for j=1:numel(names), signature.(names{j})=cfg.(names{j}); end
end

function yes=ready(file,signature)
yes=false;
if isfile(file)
    data=load(file,'complete','signature');
    yes=data.complete && isequaln(data.signature,signature);
end
end

function checkpoint(file,rows,solutions,posts,signature,complete)
temporary=[file,'.partial.mat'];
save(temporary,'rows','solutions','posts','signature','complete','-v7');
movefile(temporary,file,'f');
end

function require_match(complete,file)
if ~complete
    error('phase:tracking','Convergence, residual or branch criterion failed. Saved: %s',file);
end
end

function out=compact_modes(modes)
out=rmfield(modes,{'qx','qy','nu2','gridShape','n'});
end

function modes=restore_modes(base,d,N,k,cfg)
geometry=phase_geometry(d,N,k,cfg); modes=base;
names=fieldnames(geometry);
for side=1:numel(base)
    for j=1:numel(names), modes(side).(names{j})=geometry.(names{j}); end
end
end

function anchors=enlarge(previous,N,d)
anchors=previous; m=2*N;
for side=1:numel(previous)
    oldN=previous(side).N; oldM=2*oldN;
    C=complex(zeros(m*ones(1,2*d))); id=N-oldN+(1:oldM);
    positions=repmat({id},1,2*d);
    C(positions{:})=reshape(previous(side).c,oldM*ones(1,2*d));
    anchors(side).c=C(:); anchors(side).sourceN=oldN; anchors(side).N=N;
end
end

function anchors=translate(base,phi,d)
anchors=base; n=(-base(1).N:base(1).N-1)'; [~,n2]=ndgrid(n,n);
if d==1, index=n2(:); else, index=n2(:)+n2(:).'; index=index(:); end
for side=1:numel(base), anchors(side).c=base(side).c.*exp(1i*index*phi); end
end

function k=bloch_vector(d,group)
if d==2, k=[0;.5;0;.5];
elseif group==1, k=[0;.5]; else, k=[.5;0]; end
end

function anchors=initial_seeds(d,group)
% Select even/odd Bragg pairs at N=2. The 2D products serve only as
% starting directions for the full 4D eigenproblem at zero phase.
k=bloch_vector(d,group);
n=(-2:1)'; [x,y]=ndgrid(n,n);
central=double(x==0 & y==0);
partner=double(x==-2*k(1) & y==-2*k(2));
sides=["Lower","Upper"];
for j=1:2
    c=central+(3-2*j)*partner;
    if d==1
        branch=sprintf('B%d%s',group,sides(j));
    else
        c=kron(c(:),c(:));
        branch=char('A'+j-1);
    end
    anchors(j)=struct('c',c(:),'Branch',branch, ...
        'N',2,'sourceN',2,'eigenIndex',0); %#ok<AGROW>
end
end

function T=collect_data(cfg,signature)
files=dir(fullfile(cfg.checkpoints,'phase_d*_g*_N*_p*.mat')); parts=cell(0,1);
for j=1:numel(files)
    data=load(fullfile(files(j).folder,files(j).name),'rows','signature','complete');
    if data.complete && isequaln(data.signature,signature)
        parts{end+1,1}=data.rows; %#ok<AGROW>
    end
end
T=table();
if ~isempty(parts), T=vertcat(parts{:}); end
end

function write_data(T,cfg)
if isempty(T)
    for name=["phase_data.csv","phase_1d.csv","phase_2d.csv"]
        file=fullfile(cfg.results,name); temporary=file+".partial.csv";
        writelines(join(string(column_names()),','),temporary); movefile(temporary,file,'f');
    end
    temporary=fullfile(cfg.results,'phase_data.partial.mat');
    save(temporary,'T','-v7'); movefile(temporary,fullfile(cfg.results,'phase_data.mat'),'f');
    return;
end
T=sortrows(T,{'Dimension','N','Branch','PhaseIndex'});
temporary=fullfile(cfg.results,'phase_data.partial.mat');
save(temporary,'T','-v7'); movefile(temporary,fullfile(cfg.results,'phase_data.mat'),'f');
write_atomic(T,fullfile(cfg.results,'phase_data.csv'));
write_atomic(T(T.Dimension==1,:),fullfile(cfg.results,'phase_1d.csv'));
write_atomic(T(T.Dimension==2,:),fullfile(cfg.results,'phase_2d.csv'));
end

function write_atomic(T,file)
% Seventeen digits preserve small phase differences on a CSV round trip.
columns=cell(1,width(T));
for j=1:width(T)
    value=T.(T.Properties.VariableNames{j});
    if isnumeric(value) || islogical(value)
        columns{j}=compose('%.17g',double(value));
    else
        columns{j}='"'+replace(string(value),'"','""')+'"';
    end
end
lines=join([columns{:}],',',2);
header=join(string(T.Properties.VariableNames),',');
temporary=[file,'.partial.csv']; writelines([header;lines],temporary); movefile(temporary,file,'f');
end

function write_parameters(cfg)
fid=fopen(fullfile(cfg.results,'parameters.txt'),'w');
fprintf(fid,'Model: %s\n1D range N=%s; scan N=%s\n2D range N=%s; scan N=%s\n', ...
    cfg.model,mat2str(cfg.rangeN1),mat2str(cfg.scanN1),mat2str(cfg.rangeN2),mat2str(cfg.scanN2));
fprintf(fid,'Original Q=2N FFT mass; ordinary smallestreal eigs, tolerance %.3g.\n',cfg.eigsTolerance);
fprintf(fid,'Range phases: %d; scan phases: 1D %d, 2D %d; each adds an independent 2*pi closure.\n', ...
    cfg.phaseCount,cfg.scanPhaseCount1,cfg.scanPhaseCount2);
fprintf(fid,'L=%g, spacing=%g, FD step=%g.\n',cfg.L,cfg.spacing,cfg.fdStep);
fprintf(fid,'EvaluationScale is a numerical assessment scale, not a certified eigenvalue error bound.\n');
fclose(fid);
end
