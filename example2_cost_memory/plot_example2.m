function info=plot_example2(source,outdir)
% Separate 1D and 2D matched-target cost panels for the compact manuscript.
here=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(source) || strcmp(source,'computed')
    dataRoot=fullfile(here,'results');
else
    dataRoot=source;
end
if nargin<2 || isempty(outdir), outdir=fullfile(here,'figures'); end
for d=1:2
    assert(isfile(fullfile(dataRoot,sprintf('%dd',d),'matched_accuracy.csv')), ...
        'Run run_example2(''full'',%d) before plotting Figure 2.',d);
end
if ~isfolder(outdir), mkdir(outdir); end

methods=["PM","RealRQ_Gram"];
labels={'PM (Q = 2N)','PM + real RQ'};
colors=[0 .447 .741;.85 .325 .098];
markers={'o','s'};
lineStyles={'-','-'};
legendLocations={'southwest','southeast'};
files=strings(0,1); sources=strings(0,1); costRows=table();
for d=1:2
    inputFile=fullfile(dataRoot,sprintf('%dd',d),'matched_accuracy.csv');
    t=readtable(inputFile,'TextType','string');
    sources(end+1)=string(inputFile); %#ok<AGROW>
    fig=figure('Visible','off','Color','white','Units','centimeters', ...
        'Position',[1 1 7.5 8.4],'Renderer','painters');
    ax=axes(fig,'Position',[.24 .21 .72 .74]); hold(ax,'on');
    handles=gobjects(numel(methods),1);
    for j=1:numel(methods)
        q=sortrows(t(t.Method==methods(j),:),'Tau','descend');
        costRows=[costRows;q]; %#ok<AGROW>
        seconds=q.MedianSeconds;
        seconds(~logical(q.Reached))=NaN;
        handles(j)=plot(ax,q.Tau,seconds,'LineStyle',lineStyles{j}, ...
            'Marker',markers{j},'Color',colors(j,:), ...
            'MarkerFaceColor','white','MarkerSize',5.5,'LineWidth',1.35);
    end
    set(ax,'XScale','log','YScale','log','XDir','reverse', ...
        'XTick',sort(10.^[-3,-5,-7,-10]));
    shown=t(ismember(t.Method,methods) & logical(t.Reached),:);
    assert(~isempty(shown),'No accepted tolerance for dimension %d.',d);
    limits=[min(shown.Tau),max(shown.Tau)];
    if limits(1)==limits(2), limits=limits.*[.5 2]; end
    xlim(ax,limits);
    ylim(ax,10.^[floor(log10(min(shown.MedianSeconds))), ...
        ceil(log10(max(shown.MedianSeconds)))]);
    pad_axes(ax,.07);
    set(ax,'FontName','Times New Roman','FontSize',12.5,'LineWidth',.8, ...
        'TickDir','out','Box','on','XGrid','on','YGrid','on', ...
        'XMinorGrid','off','YMinorGrid','off','GridAlpha',.12);
    limits=ylim(ax);
    set(ax,'YTick',10.^(ceil(log10(limits(1))):floor(log10(limits(2)))));
    xlabel(ax,'Error tolerance \delta','FontName','Times New Roman','FontSize',13);
    ylabel(ax,'Median total time (s)','FontName','Times New Roman','FontSize',13);
    lgd=legend(ax,handles,labels,'Location',legendLocations{d},'FontSize',11.8, ...
        'Box','on','Color','white','EdgeColor',[.2 .2 .2],'LineWidth',.8);
    lgd.Units='normalized';
    position=lgd.Position; position(2)=position(2)+.025;
    lgd.Position=position;
    files=[files;save_figure(fig,outdir,sprintf('compact_example3_cost_%dd',d))]; %#ok<AGROW>
end
dataPath=fullfile(outdir,'compact_example3_plotted.csv');
writetable(costRows,dataPath);

info.Files=files;
info.Sources=sources;
info.DataFiles=string(dataPath);
info.CostCaption="Total computation times at matched eigenvalue error tolerances for the B1 upper branch. " ...
    +"Each method uses its smallest tested Fourier truncation meeting the tolerance; " ...
    +"times are medians of fresh repeated runs. " ...
    +"Both methods use the original Q=2N PM discretization. " ...
    +"RQ times include the common eigensolve and complete physical-space postprocessing.";
end

function pad_axes(ax,amount)
for direction={'X','Y'}
    field=direction{1};
    limits=ax.([field 'Lim']);
    span=log10(limits(2)/limits(1));
    factor=10^(amount*span);
    ax.([field 'Lim'])=[limits(1)/factor,limits(2)*factor];
end
end

function files=save_figure(fig,outdir,name)
files=string(fullfile(outdir,name))+[".pdf";".png"];
exportgraphics(fig,files(1),'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,files(2),'Resolution',300,'BackgroundColor','white');
close(fig);
end
