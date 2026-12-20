function e3_two_method_report(raw,cfg,outdir)
methods=["PM","RealRQ_Gram"];
fixed=cell(0,12);
for j=1:numel(cfg.Ngrid)
    for tau=cfg.tolerances
        for method=methods
            a=raw(raw.N==cfg.Ngrid(j) & raw.Tau==tau & raw.Method==method,:);
            if isempty(a), continue; end
            reached=height(a)==cfg.repetitions(j) && all(a.Reached);
            fixed(end+1,:)={cfg.dimension,cfg.Ngrid(j),method,tau,height(a), ...
                max(a.Error),max(a.ValidationError),median(a.CoreSeconds), ...
                median(a.PostSeconds),median(a.TotalSeconds),reached,max(a.PostScale)}; %#ok<AGROW>
        end
    end
end
F=cell2table(fixed,'VariableNames',{'Dimension','N','Method','Tau','Repeats', ...
    'MaxError','MaxValidationError','CoreSeconds','PostSeconds','MedianSeconds', ...
    'Reached','PostScale'});
writetable(F,fullfile(outdir,'fixed_N.csv'));
rows=cell(0,10);
for tau=cfg.tolerances
    for method=methods
        a=sortrows(F(F.Tau==tau & F.Method==method & F.Reached,:),{'N','MedianSeconds'});
        if isempty(a)
            rows(end+1,:)={cfg.dimension,tau,method,NaN,NaN,NaN,NaN,NaN,NaN,false}; %#ok<AGROW>
        else
            a=a(1,:);
            rows(end+1,:)={cfg.dimension,tau,method,a.N,a.MaxError,a.MaxValidationError, ...
                a.CoreSeconds,a.PostSeconds,a.MedianSeconds,true}; %#ok<AGROW>
        end
    end
end
T=cell2table(rows,'VariableNames',{'Dimension','Tau','Method','N','MaxError', ...
    'MaxValidationError','CoreSeconds','PostSeconds','MedianSeconds','Reached'});
writetable(T,fullfile(outdir,'matched_accuracy.csv'));
end
