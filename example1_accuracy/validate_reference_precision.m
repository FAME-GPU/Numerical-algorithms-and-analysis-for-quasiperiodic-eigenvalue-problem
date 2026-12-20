function validate_reference_precision(profile)
% Tighten all fitted rational problems and predict two genuinely new cells.
if nargin==0, profile='full'; end
here = fileparts(mfilename('fullpath'));
cfg = example1_config('irrational_exp');
outdir = fullfile(here,'generated','reference_validation');
if ~isfolder(outdir), mkdir(outdir); end
sequence=readtable(example1_reference_file('reference_sequence.csv'),'TextType','string');
old=readtable(example1_reference_file('reference_original.csv'),'TextType','string');
fractions = unique(sequence(:,{'p','q'}),'rows','stable');
tail = fractions(2:end,:);
tail = [tail;table([2582;4443],[1633;2810],'VariableNames',{'p','q'})];
gamma = cfg.gamma;
frozen = zeros(3,2,2); xscale = zeros(2,2);
for g = 1:2
    a = sequence(sequence.Gap==g,:);
    x = a.Gamma(2:end)-gamma;
    for side = 1:2
        y = a{2:end,4+side};
        xscale(g,side) = max(abs(x));
        frozen(:,g,side) = polyfit(x/xscale(g,side),y,2).';
    end
end
base = cfg.reference;
tight = base; tight.odeTol=1e-13; tight.maxStep=.075; tight.rootTol=2.5e-14;
records = cell(0,9);
if strcmp(profile,'pilot'), tail=tail(1,:); end
for j = 1:height(tail)
    p=tail.p(j); q=tail.q(j);
    guess = zeros(2,2);
    for g=1:2
        for side=1:2
            guess(g,side)=polyval(frozen(:,g,side),(p/q-gamma)/xscale(g,side));
        end
    end
    for level=1:2
        if level==1 && q<=1177
            a=sequence(sequence.q==q,:);
            values=[a.Lower,a.Upper]; bcs=[a.LowerBC,a.UpperBC];
        else
            cache=fullfile(outdir,sprintf('q%d_level%d.mat',q,level));
            if isfile(cache)
                a=load(cache,'values','bcs'); values=a.values; bcs=a.bcs;
            else
                settings=base; if level==2, settings=tight; end
                clock=tic;
                [values,bcs]=reference_periodic_edges(p,q,guess,cfg,settings);
                seconds=toc(clock);
                save(cache,'values','bcs','p','q','settings','seconds');
                fprintf('q=%d level=%d completed in %.1f s\n',q,level,seconds);
            end
        end
        for g=1:2
            for side=1:2
                records(end+1,:)={p,q,g,side,level,values(g,side), ...
                    guess(g,side),abs(values(g,side)-guess(g,side)),bcs(g,side)}; %#ok<AGROW>
            end
        end
        T=cell2table(records,'VariableNames',{'p','q','Gap','Side','Level', ...
            'Value','FrozenPrediction','PredictionDifference','BC'});
        writetable(T,fullfile(outdir,[profile,'_sequence.csv']));
    end
end
if strcmp(profile,'pilot')
    disp(T); return;
end
summary = cell(4,11); row=0; edgeNames=["Lower","Upper"];
for g=1:2
    for side=1:2
        a=T(T.Gap==g & T.Side==side & T.Level==1,:);
        b=T(T.Gap==g & T.Side==side & T.Level==2,:);
        [~,ia]=sort(a.q);a=a(ia,:); [~,ib]=sort(b.q);b=b(ib,:);
        original=old.Value(old.Gap==g & old.Edge==edgeNames(side));
        oldTight=fit_at(b.p(1:6)./b.q(1:6),b.Value(1:6),2,gamma);
        newReference=fit_at(b.p(end-5:end)./b.q(end-5:end),b.Value(end-5:end),2,gamma);
        newBase=fit_at(a.p(end-5:end)./a.q(end-5:end),a.Value(end-5:end),2,gamma);
        estimates=zeros(6,1); at=0;
        for count=[4,5,6]
            for degree=1:2
                at=at+1;
                estimates(at)=fit_at(b.p(end-count+1:end)./b.q(end-count+1:end), ...
                    b.Value(end-count+1:end),degree,gamma);
            end
        end
        odeChange=max(abs(a.Value-b.Value));
        fitODEChange=abs(newReference-newBase);
        oldFitChange=abs(oldTight-original);
        newFitChange=abs(newReference-original);
        fitSpread=max(abs(estimates-newReference));
        prediction=max(b.PredictionDifference(b.q>1177));
        accepted=max([odeChange,fitODEChange,oldFitChange,newFitChange,fitSpread,prediction])<1e-9;
        row=row+1;
        summary(row,:)={g,side,original,newReference,odeChange,fitODEChange,oldFitChange, ...
            newFitChange,fitSpread,prediction,accepted};
    end
end
S=cell2table(summary,'VariableNames',{'Gap','Side','OldReference','NewReference', ...
    'ODEChange','FitODEChange','OldTailFitChange','ReferenceChange','FitSpread','HeldOutPrediction','Supported'});
S.ReportingResolution=repmat(1e-8,height(S),1);
S.ReportingResolution(~S.Supported)=NaN;
writetable(S,fullfile(outdir,'summary.csv'));
reference=table(S.Gap,reshape(edgeNames(S.Side),[],1),S.NewReference,S.ReportingResolution, ...
    'VariableNames',{'Gap','Edge','Value','EmpiricalResolution'});
writetable(reference,fullfile(outdir,'reference.csv'));
disp(S);
end

function value=fit_at(ratio,y,degree,gamma)
x=ratio-gamma; scale=max(abs(x));
value=polyval(polyfit(x/scale,y,degree),0);
end
