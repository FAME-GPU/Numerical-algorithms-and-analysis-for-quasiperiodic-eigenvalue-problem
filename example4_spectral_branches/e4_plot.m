function e4_plot(state,cfg,kSuper,kProjection,output)
% Preserve the original folded-supercell versus projected-branch display.
omegaSuper = nan(size(state.superLambda));
positive = state.superLambda>=0;
omegaSuper(positive) = sqrt(state.superLambda(positive));
omegaReal = nan(size(state.real));
positive = state.real>=0;
omegaReal(positive) = sqrt(state.real(positive));
fig = figure('Visible','off','Color','w','Position',[100,100,1000,800]);
hold on; box on;
width = cfg.super.kMax;
folds = ceil(cfg.projection.kMax/width);
for fold=0:folds
    if mod(fold,2)==0, k=kSuper+fold*width; ...
    else, k=width-kSuper+fold*width; end
    X = [repmat(k(:),1,cfg.super.bands);nan(1,cfg.super.bands)];
    Y = [omegaSuper.';nan(1,cfg.super.bands)];
    plot(X(:),Y(:),'-','Color',[.8,.8,.8],'LineWidth',1);
end
plot(kProjection,omegaReal.','b-','LineWidth',1);
ax = gca;
ax.TickLabelInterpreter = 'latex';
ax.XTick = [0,cfg.projection.kMax];
ax.XTickLabel = {'$\Gamma^{\prime}$', ...
    ['$' cfg.plot.pathEnd '^{\prime}$']};
ax.FontSize = 26;
xlabel('Wave vector $k_{\parallel}$','Interpreter','latex','FontSize',28);
ylabel('Frequency $\omega=\sqrt{\lambda}$','Interpreter','latex','FontSize',28);
xlim([0,cfg.projection.kMax]);
ylim([0,cfg.plot.omegaMax]);
exportgraphics(fig,fullfile(output,'bands.png'),'Resolution',200);
close(fig);
end
