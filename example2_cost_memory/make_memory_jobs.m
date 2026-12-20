function jobs=make_memory_jobs()
% Choose matched truncations from the local timing study.
here=fileparts(mfilename('fullpath'));
work=fullfile(here,'results','memory');
costRoot=fullfile(here,'results');
if ~isfolder(fullfile(work,'diagnostics')), mkdir(fullfile(work,'diagnostics')); end
if ~isfolder(fullfile(work,'results')), mkdir(fullfile(work,'results')); end
targets=table();
for dimension=[2,1]
    file=fullfile(costRoot,sprintf('%dd',dimension),'matched_accuracy.csv');
    assert(isfile(file),'Run run_example2(''full'',%d) before the memory study.',dimension);
    T=readtable(file,'TextType','string');
    tolerances=[1e-4,1e-5,1e-7,1e-10];
    if dimension==1, tolerances=[1e-7,1e-10]; end
    T=T(ismember(T.Tau,tolerances) & T.Reached,{'Dimension','Tau','Method','N'});
    T.Method(T.Method=="RealRQ_Gram")="RealRQ";
    targets=[targets;T]; %#ok<AGROW>
end
assert(~isempty(targets),'No eligible configurations for the memory study.');
writetable(targets,fullfile(work,'targets.csv'));
rows=cell(0,7);
for dimension=[2,1]
    T=targets(targets.Dimension==dimension,:);
    for method=["PM","RealRQ"]
        A=T(T.Method==method,:);
        for N=unique(A.N).'
            tau=A.Tau(A.N==N);
            if method=="PM", tau=min(tau); end
            for tolerance=tau.'
                for repeat=1:2
                    seed=100+repeat;
                    id=replace(sprintf('d%d_%s_N%d_t%.0e_r%d',dimension,method,N,tolerance,repeat),'-','m');
                    rows(end+1,:)={string(id),dimension,tolerance,method,N,repeat,seed}; %#ok<AGROW>
                end
            end
        end
    end
end
jobs=cell2table(rows,'VariableNames',{'JobID','Dimension','Tau','Method','N','Repeat','Seed'});
jobs=sortrows(jobs,{'Repeat','Dimension','N','Method'},{'ascend','descend','ascend','ascend'});
writetable(jobs,fullfile(work,'jobs.csv'));
disp(targets);
end
