function run_example4(dimensions)
%RUN_EXAMPLE4 Recompute the two spectral-branch comparisons in Figure 4.
%   RUN_EXAMPLE4(1) or RUN_EXAMPLE4(2) computes one physical dimension.
%   Results and restart files are local to this example; both can be reused.
if nargin < 1, dimensions = 1:2; end
validateattributes(dimensions,{'numeric'},{'vector','integer','>=',1,'<=',2});
here = fileparts(mfilename('fullpath'));
for dimension = dimensions(:).'
    if dimension == 1, cfg = example4_config_1d();
    else, cfg = example4_config_2d(); end
    outputRoot = fullfile(here,'computed',sprintf('%dD',dimension));
    if ~isfolder(outputRoot), mkdir(outputRoot); end
    e4_run(cfg,outputRoot);
end
plot_example4();
end
