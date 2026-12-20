function plot_phase_results(dataDir,scanN,outdir)
% Phase variation and its numerical resolution; no eigenvalue reference.
cfg=phase_remote_config();
here=cfg.root;
if nargin<1 || isempty(dataDir), dataDir=cfg.results; end
assert(isfile(fullfile(dataDir,'phase_data.csv')),'Run run_example3 before plotting Figure 3.');
if nargin>=2
    cfg.scanN1=scanN(1); cfg.scanN2=scanN(2);
end
T=readtable(fullfile(dataDir,'phase_data.csv'),'TextType','string');
if isempty(T), fprintf('No completed phase records are available yet.\n'); return; end
if nargin<3 || isempty(outdir), outdir=fullfile(here,'figures'); end
if ~isfolder(outdir), mkdir(outdir); end
S=resolution_table(T);
writetable(S,fullfile(outdir,'plot_resolution.csv'));

scans={1,cfg.scanN1,"B1Upper",'1d';2,cfg.scanN2,"B",'2d'};
ranges={1,cfg.rangeN1,'1d';2,cfg.rangeN2,'2d'};
fid=fopen(fullfile(outdir,'plot_summary.txt'),'w','n','UTF-8');
fprintf(fid,'Phase ranges use Included=true samples; each group records its own PhaseCount.\n');
fprintf(fid,'Closure samples are excluded from ranges. Scan grids can be denser than range grids.\n');
fprintf(fid,'Numerical assessment scale = EvaluationScale + SolverResidualScale, in eigenvalue units.\n');
fprintf(fid,'A phase difference uses the sum of the current and zero-phase scales; a range uses twice the largest scale.\n');
fprintf(fid,'These are numerical assessment scales, not certified spectral-error bounds.\n');
fprintf(fid,'Complete nonzero results remain plotted; zero ranges appear as line breaks on logarithmic axes.\n');
fprintf(fid,'Incomplete groups are not precision assessments: their raw ranges stay in CSV and are omitted from figures.\n\n');

for j=1:2
    d=scans{j,1}; N=scans{j,2}; branch=scans{j,3}; suffix=scans{j,4};
    t=T(T.Dimension==d & T.N==N & T.Branch==branch,:);
    t=scan_data(t,dataDir,d,N);
    if isempty(t), continue; end
    scanS=resolution_table(t);
    s=scanS;
    if isempty(s) || ~s.Complete || ~s.ClosureAvailable || ~s.AllConverged
        fprintf(fid,'%dD scan, N=%d, branch %s: incomplete or missing; figure skipped. This is not a precision assessment.\n\n', ...
            d,N,branch);
    else
        t=t(t.PhaseIndex<=t.PhaseCount+1,:); t=sortrows(t,'PhaseIndex');
        [fig,ax]=new_panel(); draw_scan(ax,t);
        save_panel(fig,outdir,['compact_example3_phase_scan_',suffix]);
        fprintf(fid,'%dD scan, N=%d, branch %s, %d/%d phases: PM range %.6e; RQ range %.6e; numerical range scale %.6e.\n', ...
            d,N,branch,s.Phases,s.ExpectedPhases,s.PMRange,s.RQRange,s.NumericalRangeScale);
        fprintf(fid,'PM: %s; RQ: %s. Minimum tracking %.6f; all eigs converged: %d.\n\n', ...
            scale_status(s.PMRange,s.NumericalRangeScale), ...
            scale_status(s.RQRange,s.NumericalRangeScale),s.MinTracking,s.AllConverged);
    end

    R=range_table(S,ranges{j,1},ranges{j,2});
    if any(R.Complete)
        [fig,ax]=new_panel(); draw_range(ax,R);
        save_panel(fig,outdir,['compact_example3_phase_spread_',ranges{j,3}]);
    else
        fprintf(fid,'%dD range figure skipped: no complete Fourier resolution.\n',d);
    end
    writetable(R,fullfile(outdir,['plot_ranges_',ranges{j,3},'.csv']));
    fprintf(fid,'%dD ranges (maximum over tracked branches):\n',d);
    for k=1:height(R)
        if ~R.Complete(k)
            fprintf(fid,'N=%d: incomplete; raw observed PM/RQ ranges %.6e / %.6e, omitted from figure. Not a precision assessment.\n', ...
                R.N(k),R.PMRange(k),R.RQRange(k));
            continue;
        end
        fprintf(fid,'N=%d: PM %.6e (%s), RQ %.6e (%s); scale %.6e; complete %d.\n', ...
            R.N(k),R.PMRange(k),scale_status(R.PMRange(k),R.NumericalRangeScale(k)), ...
            R.RQRange(k),scale_status(R.RQRange(k),R.NumericalRangeScale(k)), ...
            R.NumericalRangeScale(k),R.Complete(k));
    end
    fprintf(fid,'\n');
end
fclose(fid);
fprintf('Saved available complete phase figures and assessment tables in %s.\n',outdir);
end

function S=resolution_table(T)
keys=unique(T(:,{'Dimension','N','Branch'}),'rows'); rows=cell(height(keys),22);
for j=1:height(keys)
    key=keys(j,:);
    group=T(T.Dimension==key.Dimension & T.N==key.N & T.Branch==key.Branch,:);
    phaseCount=group.PhaseCount(1);
    t=group(logical(group.Included),:); t=sortrows(t,'PhaseIndex');
    pm=max(t.PM)-min(t.PM); rq=max(t.RealRQ)-min(t.RealRQ);
    numerical=t.EvaluationScale+t.SolverResidualScale;
    scale=2*max(numerical);
    closure=group(group.PhaseIndex==phaseCount+1,:); base=group(group.PhaseIndex==1,:);
    pmClosure=NaN; rqClosure=NaN;
    if ~isempty(closure) && ~isempty(base)
        pmClosure=abs(closure.PM-base.PM); rqClosure=abs(closure.RealRQ-base.RealRQ);
    end
    complete=isequal(t.PhaseIndex(:),(1:phaseCount)');
    converged=all(t.SolverFlag==0); pmResolved=NaN; rqResolved=NaN;
    if complete && converged
        pmResolved=double(pm>scale); rqResolved=double(rq>scale);
    end
    rows(j,:)={key.Dimension,key.N,key.Branch,height(t),phaseCount, ...
        complete,pm,rq,scale,pmResolved,rqResolved,max(t.EvaluationScale),max(t.SolverResidualScale), ...
        max(t.SamplingScale),max(t.FDScale),max(t.RoundoffScale), ...
        min(t.Tracking),max(t.AlgebraicResidual),converged,~isempty(closure),pmClosure,rqClosure};
end
S=cell2table(rows,'VariableNames',{'Dimension','N','Branch','Phases','ExpectedPhases','Complete', ...
    'PMRange','RQRange','NumericalRangeScale','PMResolved','RQResolved', ...
    'EvaluationScale','SolverResidualScale','SamplingScale','FDScale','RoundoffScale', ...
    'MinTracking','MaxAlgebraicResidual','AllConverged','ClosureAvailable','PMClosureChange','RQClosureChange'});
end

function R=range_table(S,dimension,ns)
rows=cell(numel(ns),5); branchCount=4; if dimension==2, branchCount=2; end
for j=1:numel(ns)
    t=S(S.Dimension==dimension & S.N==ns(j),:);
    pm=NaN; rq=NaN; scale=NaN; complete=false;
    if ~isempty(t)
        pm=max(t.PMRange); rq=max(t.RQRange); scale=max(t.NumericalRangeScale);
        complete=height(t)==branchCount && all(t.Complete) && all(t.AllConverged);
    end
    rows(j,:)={ns(j),pm,rq,scale,complete};
end
R=cell2table(rows,'VariableNames',{'N','PMRange','RQRange','NumericalRangeScale','Complete'});
end

function draw_scan(ax,t)
x=t.Phi/pi; values=[t.PM,t.RealRQ]; values=values-values(1,:);
numerical=t.EvaluationScale+t.SolverResidualScale;
band=numerical+numerical(1);
handles=method_curves(ax,x,values,false);
limits=values(:); low=min(limits); high=max(limits);
span=high-low;
if span==0, span=eps(max(abs([t.PM;t.RealRQ]))); end
ylim(ax,[low-.14*span,high+.28*span]);
set(ax,'XLim',[-.025,2.025],'XTick',0:.5:2);
xlabel(ax,'Material phase $\varphi/\pi$','Interpreter','latex','FontSize',15.5);
ylabel(ax,'Change from zero phase','FontSize',15.5);
legend(ax,handles,{'PM','PM + real RQ'}, ...
    'Location','northoutside','Orientation','horizontal', ...
    'FontName','Times New Roman','FontSize',12.5, ...
    'Box','on','Color','white','EdgeColor',[.2,.2,.2],'LineWidth',.8);
if max(abs(values),[],'all')<=max(band)
    text(ax,.04,.94,'Roundoff-level variations','Units','normalized', ...
        'VerticalAlignment','top','FontName','Times New Roman','FontSize',12.5, ...
        'Color',[.35,.35,.35],'BackgroundColor','white','Margin',2);
end
end

function t=scan_data(t,dataDir,dimension,N)
csvfile=fullfile(dataDir,sprintf('phase_scan_1d_N%d.csv',N));
matfile=fullfile(dataDir,sprintf('phase_scan_1d_N%d.mat',N));
if dimension==1
    if isfile(csvfile)
        t=readtable(csvfile,'TextType','string');
    elseif isfile(matfile)
        saved=load(matfile,'scanT'); t=saved.scanT;
    else
        warning('The dense 1D scan is missing. Complete run_example3(1) for Figure 3(a).');
        t=table();
    end
end
end

function draw_range(ax,R)
values=[R.PMRange,R.RQRange]; values(~R.Complete,:)=NaN;
handles=method_curves(ax,R.N,values,true);
threshold=R.NumericalRangeScale; threshold(threshold<=0 | ~R.Complete)=NaN;
scaleLine=plot(ax,R.N,threshold,'--','Color',[.50,.50,.50],'LineWidth',1.1);
positive=[values(:);threshold]; positive=positive(isfinite(positive) & positive>0);
if isempty(positive), positive=[eps,10*eps]; end
set(ax,'YScale','log','XLim',[min(R.N)-.18,max(R.N)+.18], ...
    'XTick',R.N,'YLim',[min(positive)/2,max(positive)*2]);
top=floor(log10(max(positive))); bottom=ceil(log10(min(positive)/2));
step=max(1,ceil((top-bottom)/5));
set(ax,'YTick',sort(10.^(top:-step:bottom)));
xlabel(ax,'Fourier truncation N','FontSize',15.5);
ylabel(ax,'Maximum phase range','FontSize',15.5);
outside_legend(ax,[handles;scaleLine]);
end

function handles=method_curves(ax,x,values,logarithmic)
colors=[0,.447,.741;.85,.325,.098]; symbols={'o','s'}; handles=gobjects(2,1);
for j=1:2
    y=values(:,j);
    if logarithmic, y(y<=0)=NaN; end
    handles(j)=plot(ax,x,y,'-','Color',colors(j,:),'Marker',symbols{j}, ...
        'MarkerFaceColor','white','MarkerSize',3.8,'LineWidth',1.35, ...
        'MarkerIndices',1:max(1,ceil(numel(x)/40)):numel(x));
end
end

function [fig,ax]=new_panel()
fig=figure('Visible','off','Color','white','Units','centimeters', ...
    'Position',[1,1,10.2,6.6],'Renderer','painters');
ax=axes(fig,'Position',[.20,.23,.74,.60]); hold(ax,'on');
style_axes(ax);
end

function style_axes(ax)
hold(ax,'on');
set(ax,'FontName','Times New Roman','FontSize',14.5,'LineWidth',.9, ...
    'TickDir','out','Box','on','XGrid','on','YGrid','on', ...
    'XMinorGrid','off','YMinorGrid','off','GridAlpha',.12);
end

function outside_legend(ax,handles)
legend(ax,handles,{'PM','PM + real RQ','Numerical scale'}, ...
    'Location','northoutside','Orientation','horizontal','NumColumns',2, ...
    'FontName','Times New Roman','FontSize',11.5, ...
    'Box','on','Color','white','EdgeColor',[.2,.2,.2],'LineWidth',.8);
end

function save_panel(fig,outdir,stem)
exportgraphics(fig,fullfile(outdir,[stem,'.pdf']),'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,fullfile(outdir,[stem,'.png']),'Resolution',300,'BackgroundColor','white');
close(fig);
end

function text=scale_status(value,scale)
if isnan(value)
    text='missing';
elseif value==0
    text='zero; logarithmic line break';
elseif value<0
    text='negative; logarithmic line break';
elseif value<=scale
    text='below evaluation scale';
else
    text='above evaluation scale';
end
end
