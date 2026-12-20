function S=run_memory_study()
%RUN_MEMORY_STUDY Measure peak committed memory and working set on Windows.
% Run run_example2 first. Each measurement starts its own MATLAB process.
assert(ispc,'This optional study uses the Windows process peak counters.');
here=fileparts(mfilename('fullpath'));
matlabExe=fullfile(matlabroot,'bin','matlab.exe');
work=fullfile(here,'results','memory');
jobs=make_memory_jobs();
raw=table();
for j=1:height(jobs)
    id=char(jobs.JobID(j));
    assert(~isempty(regexp(id,'^[A-Za-z0-9_]+$','once')),'Invalid job identifier.');
    folder=fullfile(work,'diagnostics',id);
    if ~isfolder(folder), mkdir(folder); end
    fprintf('Memory measurement %d/%d: %s\n',j,height(jobs),id);
    args=sprintf('-wait -sd "%s" -logfile "%s" -batch "memory_worker(''%s'')"', ...
        here,fullfile(folder,'matlab.log'),id);
    status=run_process(matlabExe,here,args);
    assert(status==0,'MATLAB failed for %s. See %s.',id,fullfile(folder,'matlab.log'));
    result=load(fullfile(folder,'measurement.mat'),'out');
    assert(strcmp(result.out.JobID,id),'The measured job does not match the requested job.');
    row=struct2table(result.out,'AsArray',true);
    row.JobID=string(row.JobID); row.Method=string(row.Method);
    row.ExitCode=status;
    raw=[raw;row]; %#ok<AGROW>
    writetable(raw,fullfile(work,'results','raw.csv'));
end
S=summarize_memory_results();
end

function status=run_process(executable,folder,args)
info=System.Diagnostics.ProcessStartInfo();
info.FileName=executable;
info.WorkingDirectory=folder;
info.Arguments=args;
info.UseShellExecute=false;
info.CreateNoWindow=true;
worker=System.Diagnostics.Process.Start(info);
cleanup=onCleanup(@()worker.Dispose()); %#ok<NASGU>
worker.WaitForExit();
status=double(worker.ExitCode);
end
