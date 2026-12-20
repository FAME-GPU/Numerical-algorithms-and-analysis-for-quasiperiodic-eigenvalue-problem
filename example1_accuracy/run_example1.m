function run_example1(action)
%RUN_EXAMPLE1 Recompute the accuracy/window study or its reference checks.
% run_example1('all')        : 1D and 2D data, then Figure 1 (expensive).
% run_example1('1d')         : 1D data only.
% run_example1('2d')         : 2D data only (full dense 4D eigenproblems).
% run_example1('reference')  : tightened Pruefer/extrapolation checks.
% run_example1('reference_initial') : rebuild the initial rational sequence.
% run_example1('summary')    : report the saved window-comparison results.
% Missing reference tables are generated before the first accuracy run.
if nargin<1, action='all'; end
here=fileparts(mfilename('fullpath'));
switch lower(char(action))
    case 'all'
        run_data_1d();
        run_data_2d();
        plot_example1();
    case '1d'
        run_data_1d();
    case '2d'
        run_data_2d();
    case 'reference'
        validate_reference_precision('full');
        output=fullfile(here,'generated','reference_validation');
        S=readtable(fullfile(output,'summary.csv'));
        assert(all(S.Supported),'Reference checks did not all pass.');
        fresh=fullfile(here,'computed','reference');
        if ~isfolder(fresh), mkdir(fresh); end
        copyfile(fullfile(output,'summary.csv'),fullfile(fresh,'reference_summary.csv'));
        copyfile(fullfile(output,'reference.csv'),fullfile(fresh,'reference.csv'));
        copyfile(fullfile(output,'full_sequence.csv'),fullfile(fresh,'reference_check_sequence.csv'));
    case 'reference_initial'
        cfg=example1_config('irrational_exp');
        [reference,details]=build_reference(cfg);
        fresh=fullfile(here,'computed','reference');
        if ~isfolder(fresh), mkdir(fresh); end
        writetable(reference,fullfile(fresh,'reference_original.csv'));
        writetable(details.sequence,fullfile(fresh,'reference_sequence.csv'));
        output=fullfile(here,'generated','reference_initial');
        if ~isfolder(output), mkdir(output); end
        writetable(details.checks,fullfile(output,'checks.csv'));
        writetable(details.fits,fullfile(output,'fits.csv'));
        writetable(details.stability,fullfile(output,'stability.csv'));
    case 'summary'
        for dim=1:2
            file=fullfile(here,'computed',sprintf('window_summary_%dd.csv',dim));
            assert(isfile(file),'Run run_example1(''%dd'') before requesting its summary.',dim);
            S=readtable(file);
            fprintf('%dD maximum three-window difference: %.8e\n',dim,max(S.MaxWindowDifference));
            fprintf('%dD maximum FD bound: %.8e\n',dim,max(S.MaxFDBound));
        end
    otherwise
        error('Unknown action. Use all, 1d, 2d, reference, reference_initial, or summary.');
end
end
