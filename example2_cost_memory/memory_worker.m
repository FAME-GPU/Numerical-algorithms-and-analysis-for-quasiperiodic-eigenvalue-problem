function memory_worker(jobID)
% A single matched-accuracy configuration in a fresh MATLAB process.
here=fileparts(mfilename('fullpath'));
work=fullfile(here,'results','memory');
jobs=readtable(fullfile(work,'jobs.csv'),'TextType','string');
job=jobs(jobs.JobID==string(jobID),:);
assert(height(job)==1,'Unknown or duplicate memory job.');
folder=fullfile(work,'diagnostics',job.JobID);
if ~isfolder(folder), mkdir(folder); end
process=System.Diagnostics.Process.GetCurrentProcess();
release=onCleanup(@()process.Dispose()); %#ok<NASGU>
cfg=e3_two_method_config(job.Dimension);
reference=readtable(cfg.referenceFile);
rng(job.Seed,'twister');
clockCore=tic;
anchorCfg=cfg; anchorCfg.Ngrid=job.N;
anchors=e3_prepare_anchors(anchorCfg);
[mode,~]=e3_projection_iterative(job.N,cfg,anchors{1});
coreSeconds=toc(clockCore);
lambda=mode.lambda; postScale=0; supported=true; postSeconds=0;
if job.Method=="RealRQ"
    clockPost=tic;
    post=e3_rq(mode,cfg,job.Tau);
    postSeconds=toc(clockPost);
    lambda=post.lambda; postScale=post.PostScale; supported=post.Supported;
end
absoluteError=abs(lambda-reference.Value);
validation=absoluteError+reference.EmpiricalResolution+postScale;
valid=mode.solverFlag==0 && mode.algebraicResidual<=cfg.solveTolerance ...
    && mode.trackingScore>=cfg.trackingTolerance && supported;
out=struct('JobID',char(job.JobID),'Dimension',job.Dimension,'Tau',job.Tau, ...
    'Method',char(job.Method),'N',job.N,'Repeat',job.Repeat,'Seed',job.Seed, ...
    'FourierModes',numel(mode.c),'EigenpairsComputed',mode.selectionCandidates, ...
    'PM',mode.lambda,'Lambda',lambda,'Error',absoluteError, ...
    'ReferenceScale',reference.EmpiricalResolution,'PostScale',postScale, ...
    'ValidationError',validation,'Valid',double(valid), ...
    'Reached',double(valid && validation<=job.Tau), ...
    'CoreSeconds',coreSeconds,'PostSeconds',postSeconds, ...
    'AlgorithmSeconds',coreSeconds+postSeconds,'WorkerPID',double(process.Id));
% Windows retains both peak counters from process creation to this point.
process.Refresh();
out.PrivatePeakMiB=double(process.PeakPagedMemorySize64)/2^20;
out.WorkingSetPeakMiB=double(process.PeakWorkingSet64)/2^20;
assert(out.PrivatePeakMiB>0 && out.WorkingSetPeakMiB>0,'Process peak counters unavailable.');
save(fullfile(folder,'measurement.mat'),'out');
end
