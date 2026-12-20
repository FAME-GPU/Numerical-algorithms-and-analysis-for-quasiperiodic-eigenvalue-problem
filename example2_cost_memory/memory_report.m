function S=memory_report(here)
% Startup-to-task-completion native peaks retain startup memory.
targets=readtable(fullfile(here,'targets.csv'),'TextType','string');
resultDir=fullfile(here,'results');
raw=readtable(fullfile(resultDir,'raw.csv'),'TextType','string');
pairs=unique(targets(:,{'Dimension','Tau'}),'rows');
rows=cell(0,26);
for j=1:height(pairs)
    dimension=pairs.Dimension(j); tau=pairs.Tau(j);
    target=targets(targets.Dimension==dimension & targets.Tau==tau,:);
    pm=collect("PM"); rq=collect("RealRQ");
    privateReduction=NaN; privateRatio=NaN;
    residentReduction=NaN; residentRatio=NaN;
    if pm.reached && rq.reached && pm.complete && rq.complete
        privateRatio=pm.private(1)/rq.private(1);
        privateReduction=100*(1-rq.private(1)/pm.private(1));
        residentRatio=pm.resident(1)/rq.resident(1);
        residentReduction=100*(1-rq.resident(1)/pm.resident(1));
    end
    rows(end+1,:)={dimension,tau,pm.N,rq.N,pm.count,rq.count, ...
        pm.reached,rq.reached,pm.complete,rq.complete, ...
        pm.private(1),pm.private(2),pm.private(3), ...
        rq.private(1),rq.private(2),rq.private(3), ...
        pm.resident(1),pm.resident(2),pm.resident(3), ...
        rq.resident(1),rq.resident(2),rq.resident(3), ...
        privateReduction,privateRatio,residentReduction,residentRatio}; %#ok<AGROW>
end
S=cell2table(rows,'VariableNames',{'Dimension','Tau','NPM','NRQ', ...
    'RepeatsPM','RepeatsRQ','AllReachedPM','AllReachedRQ', ...
    'MemoryCompletePM','MemoryCompleteRQ', ...
    'MedianPrivatePeakMiBPM','MinPrivatePeakMiBPM','MaxPrivatePeakMiBPM', ...
    'MedianPrivatePeakMiBRQ','MinPrivatePeakMiBRQ','MaxPrivatePeakMiBRQ', ...
    'MedianWorkingSetPeakMiBPM','MinWorkingSetPeakMiBPM','MaxWorkingSetPeakMiBPM', ...
    'MedianWorkingSetPeakMiBRQ','MinWorkingSetPeakMiBRQ','MaxWorkingSetPeakMiBRQ', ...
    'PrivateReductionPercent','PrivateRatio','WorkingSetReductionPercent','WorkingSetRatio'});
S=sortrows(S,{'Dimension','Tau'},{'ascend','descend'});
writetable(S,fullfile(resultDir,'summary.csv'));
fid=fopen(fullfile(resultDir,'memory_notes.txt'),'w');
fprintf(fid,'Main statistics are startup-to-task-completion native peaks, in MiB. They include MATLAB startup and the numerical task, but not subsequent process-exit cleanup. Startup baselines are not subtracted.\n');
fprintf(fid,'PM jobs are matched by Dimension, Method and N and can be reused across targets; RQ jobs are also matched by Tau.\n');
fprintf(fid,'AllReached requires every available matched job to have Valid=1, ExitCode=0 and ValidationError<=the reported Tau.\n');
fprintf(fid,'Repeats counts all available matched jobs, including failures; it does not assert that a planned repetition count is complete.\n');
fprintf(fid,'Memory statistics include all available finite native peaks, including failed jobs. Missing measurements are never replaced by zero.\n');
fprintf(fid,'Reduction percentages and PM/RQ ratios are reported only when both methods pass and both repetitions contain both native peaks.\n');
fclose(fid);
disp(S(:,{'Dimension','Tau','NPM','NRQ','RepeatsPM','RepeatsRQ', ...
    'AllReachedPM','AllReachedRQ','PrivateReductionPercent','WorkingSetReductionPercent'}));

    function out=collect(method)
        t=target(string(target.Method)==method,:);
        out=struct('N',NaN,'count',0,'reached',false,'complete',false, ...
            'private',[NaN,NaN,NaN],'resident',[NaN,NaN,NaN]);
        if isempty(t), return; end
        out.N=t.N(1);
        r=raw(raw.Dimension==dimension & string(raw.Method)==method & raw.N==out.N,:);
        if method=="RealRQ", r=r(r.Tau==tau,:); end
        out.count=height(r);
        if isempty(r), return; end
        out.reached=all(r.Valid==1 & r.ExitCode==0 ...
            & isfinite(r.ValidationError) & r.ValidationError<=tau);
        out.complete=isequal(sort(r.Repeat),[1;2]) && ...
            all(isfinite(r.PrivatePeakMiB) & isfinite(r.WorkingSetPeakMiB));
        out.private=peak_stats(r.PrivatePeakMiB);
        out.resident=peak_stats(r.WorkingSetPeakMiB);
    end
end

function z=peak_stats(x)
x=x(isfinite(x));
if isempty(x), z=[NaN,NaN,NaN];
else, z=[median(x),min(x),max(x)]; end
end
