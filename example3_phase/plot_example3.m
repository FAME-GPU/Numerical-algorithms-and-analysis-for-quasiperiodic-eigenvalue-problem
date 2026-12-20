function plot_example3(dataDir,outdir)
% Plot phase scans and phase ranges from the output of run_example3.
cfg=phase_remote_config();
if nargin<1 || isempty(dataDir) || strcmp(dataDir,'results'), dataDir=cfg.results; end
if nargin<2 || isempty(outdir), outdir=fullfile(cfg.root,'figures'); end
plot_phase_results(dataDir,[cfg.scanN1,cfg.scanN2],outdir);
end
