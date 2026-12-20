function summary=summarize_example2(source)
% Rebuild matched-accuracy tables from raw repetitions without an eigensolve.
here=fileparts(mfilename('fullpath'));
if nargin<1 || strcmp(source,'computed'), dataRoot=fullfile(here,'results');
else, dataRoot=source; end
summary=table();
for dimension=1:2
    cfg=e3_two_method_config(dimension);
    input=fullfile(dataRoot,sprintf('%dd',dimension),'diagnostics','raw_runs.csv');
    assert(isfile(input),'Run run_example2(''full'',%d) first.',dimension);
    raw=readtable(input,'TextType','string');
    outdir=fullfile(here,'results','reprocessed',sprintf('%dd',dimension));
    if ~isfolder(outdir), mkdir(outdir); end
    e3_two_method_report(raw,cfg,outdir);
    T=readtable(fullfile(outdir,'matched_accuracy.csv'),'TextType','string');
    A=T(T.Method=="PM",:); B=T(T.Method=="RealRQ_Gram",:);
    S=table(A.Dimension,A.Tau,A.N,B.N,A.MedianSeconds,B.MedianSeconds, ...
        A.MedianSeconds./B.MedianSeconds,A.Reached & B.Reached, ...
        'VariableNames',{'Dimension','Tolerance','PM_N','RQ_N','PMSeconds', ...
        'RQSeconds','PMOverRQ','BothReached'});
    writetable(S,fullfile(outdir,'comparison.csv'));
    summary=[summary;S]; %#ok<AGROW>
end
disp(summary);
end
