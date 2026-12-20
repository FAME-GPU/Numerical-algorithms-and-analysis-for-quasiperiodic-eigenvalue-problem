function S=summarize_memory_results()
% Recreate the peak-memory summary from locally measured MATLAB jobs.
here=fileparts(mfilename('fullpath'));
work=fullfile(here,'results','memory');
assert(isfile(fullfile(work,'results','raw.csv')) && isfile(fullfile(work,'targets.csv')), ...
    'Run run_memory_study first.');
S=memory_report(work);
end
