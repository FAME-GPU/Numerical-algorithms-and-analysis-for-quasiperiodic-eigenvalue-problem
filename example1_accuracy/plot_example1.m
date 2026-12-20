function info=plot_example1(source,outdir)
% Reference errors over the four tracked branches.
root=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(source), source='computed'; end
if nargin<2 || isempty(outdir), outdir=fullfile(root,'figures'); end
one=fullfile(root,source); two=one;
refdir=fullfile(one,'reference');
assert(isfile(fullfile(one,'accuracy_1d.csv')) && isfile(fullfile(two,'accuracy_2d.csv')) ...
    && isfile(fullfile(refdir,'reference_summary.csv')), ...
    'Run run_example1 before plotting Figure 1.');
if ~isfolder(outdir), mkdir(outdir); end
S=readtable(fullfile(refdir,'reference_summary.csv'));
assert(all(S.Supported),'Complete the reference checks before plotting.');
A1=readtable(fullfile(one,'accuracy_1d.csv'),'TextType','string');
A1=A1(:,{'N','Gap','Edge','PM','RealRQ'});
A2=readtable(fullfile(two,'accuracy_2d.csv'),'TextType','string');
A2.Gap=str2double(extractBetween(A2.State,2,2));
A2.Edge=extractAfter(A2.State,'-');
A2=A2(:,{'N','Gap','Edge','PM','RealRQ'});
accuracy={A1,A2};
referenceScale=max(S.ReportingResolution);
colors=[0 .447 .741;.85 .325 .098]; markers={'o','s'};
methods={'PM (Q = 2N)','PM + real RQ'};

accuracyData=table();
accuracyFiles=strings(0,1);
for dim=1:2
    fig=new_figure();
    ax=axes(fig,'Position',[.24 .21 .72 .74]); hold(ax,'on');
    A=accuracy{dim}; Ns=unique(A.N).'; errors=zeros(numel(Ns),2);
    edgeNames=["Lower","Upper"];
    A.Reference=zeros(height(A),1);
    for g=1:2
        for side=1:2
            take=A.Gap==g & A.Edge==edgeNames(side);
            A.Reference(take)=S.NewReference(S.Gap==g & S.Side==side);
        end
    end
    A.PMError=abs(A.PM-A.Reference);
    A.RealError=abs(A.RealRQ-A.Reference);
    A.PMResolved=A.PMError>=referenceScale;
    A.RQResolved=A.RealError>=referenceScale;
    resultDir=fullfile(root,'generated','figure1_derived',source,sprintf('%dd',dim));
    if ~isfolder(resultDir), mkdir(resultDir); end
    writetable(A,fullfile(resultDir,'accuracy.csv'));
    for j=1:numel(Ns)
        t=A(A.N==Ns(j),:);
        assert(height(t)==4,'Expected four tracked branches at N=%d.',Ns(j));
        errors(j,:)=[max(t.PMError),max(t.RealError)];
    end
    span=max(1,max(Ns)-min(Ns));
    xlimits=[min(Ns)-.06*span,max(Ns)+.06*span];
    ref=referenceScale;
    ylimits=[min(ref/10,min(errors,[],'all')/3),max(errors,[],'all')*20];
    patch(ax,xlimits([1,2,2,1]),[ylimits(1),ylimits(1),ref,ref], ...
        [.94 .94 .94],'EdgeColor','none','HandleVisibility','off');
    yline(ax,ref,':','Color',[.55 .55 .55],'HandleVisibility','off');
    text(ax,min(Ns)+.04*span,ref*1.5,'Reference scale', ...
        'Color',[.4 .4 .4],'FontName','Times New Roman','FontSize',11.8, ...
        'VerticalAlignment','bottom');
    handles=gobjects(2,1);
    for method=1:2
        shown=errors(:,method);
        handles(method)=plot(ax,Ns,shown,['-',markers{method}], ...
            'Color',colors(method,:),'MarkerFaceColor',colors(method,:), ...
            'MarkerSize',5.5,'LineWidth',1.35);
        below=errors(:,method)<ref;
        plot(ax,Ns(below),shown(below),markers{method}, ...
            'Color',colors(method,:),'MarkerFaceColor','white', ...
            'MarkerSize',5.5,'LineWidth',1.35, ...
            'HandleVisibility','off');
    end
    set(ax,'YScale','log','XTick',Ns);
    xlim(ax,xlimits); ylim(ax,ylimits);
    xlabel(ax,'Fourier truncation N','FontSize',13);
    ylabel(ax,'Maximum reference difference','FontSize',13);
    axes_style(ax);
    ax.YTick=sort(unique([ax.YTick,ref]));
    lgd=legend(ax,handles,methods,'Location','northeast','FontSize',11.8, ...
        'Box','on','Color','white','EdgeColor',[.2 .2 .2],'LineWidth',.8);
    lgd.Units='normalized';
    position=lgd.Position; position(2)=position(2)+.025;
    lgd.Position=position;
    accuracyFiles=[accuracyFiles;save_figure(fig,outdir, ...
        sprintf('compact_example1_accuracy_%dd',dim))]; %#ok<AGROW>
    t=table(repmat(dim,numel(Ns),1),Ns(:),errors(:,1),errors(:,2), ...
        repmat(ref,numel(Ns),1),'VariableNames', ...
        {'Dimension','N','MaxPMError','MaxRQError','ReferenceResolution'});
    accuracyData=[accuracyData;t]; %#ok<AGROW>
end
accuracyPath=fullfile(outdir,'compact_example1_accuracy_data.csv');
writetable(accuracyData,accuracyPath);

info.Files=accuracyFiles;
info.DataFiles=string(accuracyPath);
info.Captions="Maximum absolute reference error over all four tracked branches. " ...
    +"Panels show 1D N=2,...,6 and 2D N=2,...,5. The RQ retains the original PM field. " ...
    +"All points retain their computed absolute differences from the references. " ...
    +"Open markers indicate values below the empirical reporting threshold 1e-8; " ...
    +"no accuracy ranking is inferred below this threshold.";
info.Sources=string({one;two;refdir});
end

function fig=new_figure()
fig=figure('Visible','off','Color','white','Units','centimeters', ...
    'Position',[1 1 7.5 8.4],'Renderer','painters');
end

function axes_style(ax)
set(ax,'FontName','Times New Roman','FontSize',12.5,'LineWidth',.8, ...
    'Box','on','TickDir','out','XGrid','on','YGrid','on', ...
    'XMinorGrid','off','YMinorGrid','off','GridAlpha',.12);
limits=ylim(ax);
exponents=ceil(log10(limits(1))):floor(log10(limits(2)));
if numel(exponents)>8, exponents=exponents(1:2:end); end
set(ax,'YTick',10.^exponents);
end

function files=save_figure(fig,outdir,name)
files=string(fullfile(outdir,name))+[".pdf";".png"];
exportgraphics(fig,files(1),'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,files(2),'Resolution',300,'BackgroundColor','white');
close(fig);
end
