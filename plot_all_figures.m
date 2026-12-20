function plot_all_figures(action)
%PLOT_ALL_FIGURES Plot local results or compute all four examples first.
%   plot_all_figures('compute') runs the full numerical studies (expensive).
%   plot_all_figures reuses computed results without launching eigensolves.
if nargin==0, action='plot'; end
action=validatestring(action,{'plot','compute'});
root=fileparts(mfilename('fullpath'));
folders={'example1_accuracy','example2_cost_memory', ...
    'example3_phase','example4_spectral_branches'};
original=pwd;
restore=onCleanup(@()cd(original)); %#ok<NASGU>
for k=1:4
    cd(fullfile(root,folders{k}));
    if strcmp(action,'compute')
        fprintf('\nComputing Example %d.\n',k);
        feval(sprintf('run_example%d',k));
        % Examples 1 and 4 plot their results at the end of each run.
        if k==1 || k==4, continue; end
    end
    fprintf('\nPlotting Figure %d from local results.\n',k);
    feval(sprintf('plot_example%d',k));
end
fprintf('\nSee the figures/ directory in each example folder.\n');
end
