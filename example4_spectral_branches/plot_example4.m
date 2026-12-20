function plot_example4(source)
%PLOT_EXAMPLE4 Draw Figure 4(a,b) from the results of run_example4.
here = fileparts(mfilename('fullpath'));
if nargin<1 || strcmp(source,'computed'), source=fullfile(here,'computed'); end
out = fullfile(here,'figures');
if ~isfolder(out), mkdir(out); end
summary = cell(2,1);
for dimension = 1:2
    folder = fullfile(source,sprintf('%dD',dimension),'results');
    if ~isfile(fullfile(folder,'bands.csv')) || ~isfile(fullfile(folder,'supercell.csv'))
        fprintf('Run run_example4(%d) for the %dD panel.\n',dimension,dimension);
        continue
    end
    B = sortrows(readtable(fullfile(folder,'bands.csv')),{'KIndex','Band'});
    S = sortrows(readtable(fullfile(folder,'supercell.csv')),{'KIndex','Band'});
    k = unique(B.PathK,'stable');
    kCell = unique(S.PathK,'stable');
    bands = max(B.Band); cellBands = max(S.Band);
    omegaRQ = reshape(B.OmegaRealRQ,bands,[]);
    omegaCell = reshape(S.Omega,cellBands,[]);
    limits = [.12,.06]; ceiling = limits(dimension);
    omegaRQ = omegaRQ(any(omegaRQ <= ceiling,2),:);
    omegaCell = omegaCell(any(omegaCell <= ceiling,2),:);
    fig = figure('Visible','off','Color','white','Units','centimeters', ...
        'Position',[1 1 7.5 8.4],'Renderer','painters');
    closeFigure = onCleanup(@()close(fig));
    ax = axes(fig,'Position',[.24 .21 .72 .74]); hold(ax,'on');
    width = kCell(end);
    y = [omegaCell.';nan(1,size(omegaCell,1))];
    for fold = 0:ceil(k(end)/width)
        if mod(fold,2)==0, x=kCell+fold*width;
        else, x=width-kCell+fold*width; end
        x=[repmat(x,1,size(omegaCell,1));nan(1,size(omegaCell,1))];
        plot(ax,x(:),y(:),'-','Color',[.79 .79 .79],'LineWidth',.45);
    end
    plot(ax,k,omegaRQ.','-','Color',[0 .447 .741],'LineWidth',.85);
    xlabel(ax,'Physical phase \kappa','FontSize',13);
    ylabel(ax,'Frequency \omega','FontSize',13);
    xlim(ax,[0,.5]); ylim(ax,[0,ceiling]); xticks(ax,0:.1:.5);
    if dimension==1, yticks(ax,0:.03:.12); else, yticks(ax,0:.02:.06); end
    set(ax,'FontName','Times New Roman','FontSize',12.5,'LineWidth',.8, ...
        'Box','on','TickDir','out','XMinorTick','off','YMinorTick','off');
    pbaspect(ax,[1 1 1]);
    stem=fullfile(out,sprintf('compact_example4_bands_%dd',dimension));
    exportgraphics(fig,[stem '.pdf'],'ContentType','vector','BackgroundColor','white');
    exportgraphics(fig,[stem '.png'],'Resolution',300,'BackgroundColor','white');
    clear closeFigure;
    summary{dimension}=table(dimension,numel(k),bands,numel(kCell),cellBands, ...
        'VariableNames',{'PhysicalDimension','PathPoints','RQBranches', ...
        'SupercellPathPoints','SupercellBranches'});
end
valid=~cellfun(@isempty,summary);
assert(any(valid),'Run run_example4 before plotting Figure 4.');
writetable(vertcat(summary{valid}),fullfile(out,'display_summary.csv'));
fprintf('Figure 4 panels: %s\n',out);
end
