function run_example3(dimension)
%RUN_EXAMPLE3 Recompute the material-phase study for manuscript Example 3.
%   run_example3() computes both dimensions, followed by the dense 1D scan.
%   run_example3(1) computes only 1D; run_example3(2) computes only 2D.
%   Computation writes results/ and checkpoints/; no figures are made here.
if nargin<1, dimension=[1,2]; end
validateattributes(dimension,{'numeric'},{'vector','integer','>=',1,'<=',2});
run_phase_remote(dimension);
if any(dimension==1)
    cfg=phase_remote_config();
    run_phase_scan_1d(cfg.scanN1,cfg.scanPhaseCount1);
end
fprintf('Run plot_example3 to plot the computed results.\n');
end
