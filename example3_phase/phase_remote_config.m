function cfg=phase_remote_config()
% Change the resolution lists here; the computation never plots figures.
cfg.root=fileparts(mfilename('fullpath'));
cfg.rangeN1=2:8; cfg.rangeN2=2:6;
cfg.scanN1=7; cfg.scanN2=6;
cfg.phaseCount=37;
cfg.scanPhaseCount1=161; cfg.scanPhaseCount2=37;
cfg.p=[sqrt(2);sqrt(5)];
cfg.R=[1/sqrt(3),sqrt(2/3);-sqrt(2/3),1/sqrt(3)];
cfg.aspect=1.25; cfg.L=131072; cfg.spacing=.02; cfg.fdStep=1e-7;
cfg.materialTolerance=1e-16; cfg.materialQ0=32;
cfg.eigsTolerance=2e-13; cfg.maxIterations=4000;
cfg.maxEigenpairs1D=256; cfg.maxEigenpairs2D=2048;
cfg.countGrowth=1.5; cfg.rankPadding=.25; cfg.rankMargin=8;
cfg.krylovFactor=2; cfg.minTracking=.5;
cfg.residualTolerance=5e-11; cfg.clusterTolerance=2e-12;
cfg.model='smooth_product_bragg_v2';
cfg.results=fullfile(cfg.root,'results');
cfg.checkpoints=fullfile(cfg.root,'checkpoints');
end
