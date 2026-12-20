function validate_cost_reference(profile)
% Independent empirical reference checks for the B1 upper branch only.
if nargin==0, profile='full'; end
profile=validatestring(profile,{'full','probe','probe_local'});
here = fileparts(mfilename('fullpath'));
outdir = fullfile(here,'results','reference_checks');
if ~isfolder(outdir), mkdir(outdir); end
p1 = sqrt(2); gamma = sqrt(5)/p1;
parent = @(x,y) 2+exp(.5*cos(x)+1.3*cos(y));
bounds = [2+exp(-1.8),2+exp(1.8)];
% The initial rational-cell problem is common to Examples 1 and 2.
example1=fullfile(fileparts(here),'example1_accuracy');
assert(isfile(fullfile(example1,'example1_reference_file.m')), ...
    'Keep example1_accuracy and example2_cost_memory in the same parent directory.');
previous=path;
restorePath=onCleanup(@()path(previous)); %#ok<NASGU>
addpath(example1,'-begin');
source=readtable(example1_reference_file('reference_check_sequence.csv'));
base=readtable(example1_reference_file('reference.csv'));
scale=sqrt(mean(base.Value(base.Gap==1))*mean(bounds));
if ~strcmp(profile,'full')
    assert(isfile(fullfile(outdir,'q2810_ultra.mat')),'First run validate_cost_reference.');
    probe_roundoff(p1,parent,bounds,outdir,strcmp(profile,'probe_local'),scale);
    return
end
source = source(source.Gap==1 & source.Side==2 & source.Level==2,:);
[~,order] = sort(source.q); source = source(order,:);

% This cross-check uses the same irrational frequencies, with refined FFT mass.
spectral = fft_crosscheck(parent,p1,gamma,outdir);
disp(spectral);

settings = struct('odeTol',3e-14,'maxStep',.025,'rootTol',5e-15,'segmentLength',64);
fine = settings; fine.maxStep = .0125;
records = cell(height(source),11);
for j=1:height(source)
    p=source.p(j); q=source.q(j); guess=source.Value(j);
    cache=fullfile(outdir,sprintf('q%d_ultra.mat',q));
    if isfile(cache)
        z=load(cache); value=z.value; correction=z.correction;
        shots=z.shots; seconds=z.seconds;
    else
        clock=tic;
        [value,correction,shots]=shoot_upper(p,q,guess,p1,parent,bounds,scale,settings);
        seconds=toc(clock);
        save(cache,'p','q','value','correction','shots','seconds','settings');
    end
    stepValue=NaN; stepChange=NaN;
    if j>height(source)-3
        cache=fullfile(outdir,sprintf('q%d_halfstep.mat',q));
        if isfile(cache)
            z=load(cache); stepValue=z.valueFine;
        else
            clock=tic;
            [valueFine,correctionFine,shotsFine]=shoot_upper( ...
                p,q,value,p1,parent,bounds,scale,fine);
            stepValue=valueFine; elapsed=toc(clock);
            save(cache,'p','q','valueFine','correctionFine','shotsFine','elapsed','fine');
        end
        stepChange=abs(stepValue-value);
    end
    records(j,:)={p,q,guess,value,abs(value-guess),stepValue,stepChange, ...
        correction,shots,seconds,string(ternary(mod(p,2)==0,'DD','DN'))};
    T=cell2table(records(1:j,:),'VariableNames',{'p','q','PreviousTight', ...
        'Ultra','ToleranceChange','HalfStep','StepChange','RootCorrection', ...
        'Shots','Seconds','BC'});
    writetable(T,fullfile(outdir,'sequence.csv'));
    fprintf('q=%d upper=%.16g change=%.3g halfstep=%.3g shots=%d time=%.1fs\n', ...
        q,value,abs(value-guess),stepChange,shots,seconds);
end

ratio=T.p./T.q; values=T.Ultra;
central=fit_value(ratio(end-5:end),values(end-5:end),2,gamma,gamma);
old=fit_value(ratio(end-5:end),T.PreviousTight(end-5:end),2,gamma,gamma);
frozen=ratio(1:6); frozenValues=values(1:6);
predicted=fit_value(frozen,frozenValues,2,gamma,ratio(7:8));
heldOut=max(abs(predicted-values(7:8)));
quadratic=zeros(3,1); linear=zeros(3,1);
for count=4:6
    ids=height(T)-count+1:height(T);
    quadratic(count-3)=fit_value(ratio(ids),values(ids),2,gamma,gamma);
    linear(count-3)=fit_value(ratio(ids),values(ids),1,gamma,gamma);
end
updated=values; keep=isfinite(T.HalfStep); updated(keep)=T.HalfStep(keep);
stepFit=fit_value(ratio(end-5:end),updated(end-5:end),2,gamma,gamma);
quadSpread=max(abs(quadratic-central)); linearSpread=max(abs(linear-central));
fitODE=abs(central-old); stepChange=max(T.StepChange,[],'omitnan');
stepFitChange=abs(stepFit-central);
fftDifference=max(abs(spectral.Value-central));
fftChange=max(spectral.MassChange);
checks=[fitODE,stepChange,stepFitChange,quadSpread,heldOut,fftDifference,fftChange];
probe_roundoff(p1,parent,bounds,outdir,false,scale);
probe_roundoff(p1,parent,bounds,outdir,true,scale);
probeFile=fullfile(outdir,'roundoff_probe.csv');
P=readtable(probeFile); probeChange=max(abs(P.ChangeFromUltra));
localFile=fullfile(outdir,'local_time_probe.csv');
P=readtable(localFile); localStepChange=abs(diff(P.Value));
checks=[checks,probeChange,localStepChange];
assert(all(isfinite(checks)),'A reference check returned a nonfinite value.');
largest=max(checks);
reporting=NaN;
if largest<=1e-13, reporting=1e-12;
elseif largest<=1e-12, reporting=5e-12;
elseif largest<=1e-11, reporting=2e-11;
end
S=table(central,fitODE,stepChange,stepFitChange,quadSpread,linearSpread, ...
    heldOut,fftDifference,fftChange,probeChange,localStepChange,largest,reporting, ...
    'VariableNames',{'Central','FitODEChange','MaxStepChange','FitStepChange', ...
    'QuadraticSpread','LinearSpreadDiagnostic','FrozenHeldOutChange', ...
    'FFTReferenceDifference','FFTMassChange','MaxProbeChange','LocalTimeStepChange', ...
    'MaxCheckChange','EmpiricalResolution'});
writetable(S,fullfile(outdir,'summary.csv')); disp(S);
reference=table(1,"Upper",central,reporting,isfinite(reporting), ...
    'VariableNames',{'Gap','Edge','Value','EmpiricalResolution','Stable'});
writetable(reference,fullfile(outdir,'reference.csv'));
notes=["Only the B1 upper branch is tested. All eight rational cells are recomputed."; ...
    "Central: quadratic extrapolation of the latest six ultra-tight rational edges."; ...
    "The first six ultra-tight cells predict the last two without refitting."; ...
    "The latest three cells are checked again at half the maximum ODE step."; ...
    "The largest cell is also checked by scalar shooting and equivalent local-time integration."; ...
    "Absolute-time small-step roundoff differences remain included in the empirical scale."; ...
    "Linear fits are lower-order diagnostics, not the prespecified extrapolation model."; ...
    "All differences and the reporting resolution are empirical, not rigorous error bounds."];
writelines(notes,fullfile(outdir,'README.txt'));
end

function [value,correction,shots]=shoot_upper(p,q,guess,p1,parent,bounds,s,settings)
L=pi*q/p1;
kappa=p*pi/(2*L);
bracket=kappa^2./bounds([2,1]);
value=guess; shots=0;
for iteration=1:60
    [residual,derivative]=phase_residual(p,q,value,p1,parent,s,settings,true);
    shots=shots+1;
    correction=residual/derivative;
    if abs(correction)<=settings.rootTol, return; end
    if residual<0, bracket(1)=value; else, bracket(2)=value; end
    if diff(bracket)<=2*settings.rootTol
        value=mean(bracket); correction=diff(bracket)/2; return;
    end
    next=value-correction;
    if ~isfinite(next) || next<=bracket(1) || next>=bracket(2)
        next=mean(bracket);
    end
    value=next;
end
error('Pruefer Newton iteration did not converge at p/q=%d/%d.',p,q);
end

function [residual,derivative]=phase_residual(p,q,value,p1,parent,s,settings,withSensitivity)
L=pi*q/p1;
opts=odeset('RelTol',settings.odeTol,'AbsTol',settings.odeTol,'MaxStep',settings.maxStep);
phase=0; derivative=0; turns=0;
breaks=unique([0:settings.segmentLength:L,L]);
for j=1:numel(breaks)-1
    initial=phase;
    if withSensitivity, initial=[phase;derivative]; end
    if isfield(settings,'localTime') && settings.localTime
        offset=breaks(j);
        [~,z]=ode113(@(t,z) rhs(offset+t,z),[0,diff(breaks(j:j+1))],initial,opts);
    else
        [~,z]=ode113(@rhs,breaks(j:j+1),initial,opts);
    end
    cycles=floor(z(end,1)/pi);
    phase=z(end,1)-cycles*pi; turns=turns+cycles;
    if withSensitivity, derivative=z(end,2); end
end
residual=(turns-floor(p/2))*pi+phase-mod(p,2)*pi/2;

    function dz=rhs(x,z)
        e=parent(p1*x,p1*(p/q)*x);
        sin2=sin(z(1))^2; cos2=cos(z(1))^2;
        dz=s*cos2+value*e/s*sin2;
        if withSensitivity
            dz=[dz;(value*e/s-s)*sin(2*z(1))*z(2)+e/s*sin2];
        end
    end
end

function probe_roundoff(p1,parent,bounds,outdir,localTime,s)
p=4443; q=2810;
a=load(fullfile(outdir,'q2810_ultra.mat')); guess=a.value;
methods=["Scalar-fzero","Sensitivity-Newton","Sensitivity-Newton"];
steps=[.0125,.025,.0125]; lengths=[64,8,8];
name='roundoff_probe.csv';
if localTime
    methods=methods(2:3); steps=steps(2:3); lengths=lengths(2:3);
    name='local_time_probe.csv';
end
rows=cell(numel(steps),9);
for j=1:numel(steps)
    settings=struct('odeTol',3e-14,'maxStep',steps(j), ...
        'rootTol',5e-15,'segmentLength',lengths(j),'localTime',localTime);
    clock=tic;
    [residual,derivative]=phase_residual(p,q,guess,p1,parent,s,settings,true);
    if methods(j)=="Scalar-fzero"
        f=@(x) phase_residual(p,q,x,p1,parent,s,settings,false);
        value=fzero(f,guess+[-1,1]*1e-10,optimset('TolX',5e-15,'Display','off'));
    else
        value=shoot_upper(p,q,guess,p1,parent,bounds,s,settings);
    end
    seconds=toc(clock);
    rows(j,:)={methods(j),steps(j),lengths(j),value,value-guess, ...
        residual,derivative,residual/derivative,seconds};
    T=cell2table(rows(1:j,:),'VariableNames',{'Method','MaxStep','SegmentLength', ...
        'Value','ChangeFromUltra','ResidualAtUltra','SensitivityAtUltra', ...
        'CorrectionAtUltra','Seconds'});
    writetable(T,fullfile(outdir,name)); disp(T(end,:));
end
end

function T=fft_crosscheck(parent,p1,gamma,outdir)
levels=[12,10,8]; rows=zeros(6,7); at=0; anchor=[];
for N=levels
    n=(-N:N-1)'; [n1,n2]=ndgrid(n,n);
    nu=p1*n1(:)+p1*gamma*(n2(:)+.5);
    pair=n1(:)==0 & (n2(:)==0 | n2(:)==-1);
    for factor=[8,16]
        Q=factor*N; y=2*pi*(0:Q-1)'/Q;
        ehat=fft2(parent(y,y'))/Q^2;
        a=mod(n1(:)-n1(:)',Q)+1; b=mod(n2(:)-n2(:)',Q)+1;
        M=ehat(sub2ind([Q,Q],a,b)); M=(M+M')/2;
        [V,D]=eig(diag(nu.^2),M,'chol'); lambda=real(diag(D));
        candidates=find(lambda>.4 & lambda<.55);
        if isempty(anchor)
            scores=sum(abs(V(pair,candidates)).^2,1);
        else
            [~,pos]=ismember(n,anchor.n);
            C=reshape(anchor.c,numel(anchor.n),numel(anchor.n));
            c=reshape(C(pos,pos),[],1); Mc=M*c;
            scores=abs(c'*M*V(:,candidates)).^2 ...
                ./real(c'*Mc)./real(sum(conj(V(:,candidates)).*(M*V(:,candidates)),1));
        end
        [tracking,best]=max(scores); c=V(:,candidates(best));
        Mc=M*c; Kc=nu.^2.*c;
        value=real(c'*Kc)/real(c'*Mc);
        residual=norm(Kc-value*Mc)/(norm(Kc)+abs(value)*norm(Mc));
        if factor==8, first=value; else, anchor=struct('n',n,'c',c); end
        at=at+1; rows(at,:)=[N,Q,value,residual,tracking,abs(value-first),nnz(pair)];
    end
end
T=array2table(rows,'VariableNames',{'N','Q','Value','AlgebraicResidual', ...
    'Tracking','MassChange','BraggPairSize'});
writetable(T,fullfile(outdir,'fft_crosscheck.csv'));
end

function value=fit_value(ratio,y,degree,gamma,evaluation)
x=ratio-gamma; scale=max(abs(x));
value=polyval(polyfit(x/scale,y,degree),(evaluation-gamma)/scale);
end

function result=ternary(condition,a,b)
if condition, result=a; else, result=b; end
end
