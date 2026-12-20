function [out,trace,plan] = e3_rq(mode,cfg,tau)
% All setup, internal reference and parameter searches belong to this cost.
clockTotal = tic;
clockSetup = tic;
field = e3_field(mode,cfg);
setupSeconds = toc(clockSetup);
clockCalibration = tic;
meanRef = field.mean(0);
levels = cfg.postL0*2.^(0:cfg.maxWindowDoublings);
samplingTarget = cfg.budgetSampling*tau;
fdTarget = cfg.budgetFD*tau;
windowTarget = cfg.budgetWindow*tau;
materialTarget = cfg.budgetMaterial*tau;
s = cfg.postS0;
h = cfg.postH0;
coefficient = 0;
for c = 1:size(cfg.centers,1)
    test = field.evaluate(0,s,cfg.postL0,cfg.centers(c,:));
    coefficient = max(coefficient,test.fdCoefficient);
end
h = min(h,0.8*sqrt(fdTarget/coefficient));
rows = cell(0,17);
supported = false;
samplingScale = Inf;
fdScale = Inf;
windowScale = Inf;
materialScale = Inf;
postScale = Inf;
for sampleLevel = 0:cfg.maxSamplingHalvings
    meanRef = field.mean(h);
    count = 0;
    allSampling = true;
    allMaterial = true;
    for j = 1:numel(levels)
        L = levels(j);
        probeDistance = 0;
        probeScale = meanRef.scale0;
        probeReject = false;
        for c = 1:size(cfg.centers,1)
            probe = field.probe(L,cfg.centers(c,:));
            distance = abs(probe.real0-meanRef.lambda0);
            uncertainty = probe.gramScale+meanRef.scale0;
            probeDistance = max(probeDistance,distance);
            probeScale = max(probeScale,uncertainty);
            probeReject = probeReject || (probe.gramStable && meanRef.stable ...
                && distance-uncertainty>windowTarget);
        end
        if probeReject
            count = 0;
            samplingScale = Inf;
            fdScale = Inf;
            windowScale = probeDistance;
            materialScale = probeScale;
            postScale = Inf;
            rows(end+1,:) = {mode.N,tau,sampleLevel,L,s,h,NaN,samplingScale, ...
                fdScale,windowScale,materialScale,postScale,false,false,count,meanRef.Q,true}; %#ok<AGROW>
            continue;
        end
        while true
            samplingScale = 0;
            fdScale = 0;
            windowScale = 0;
            materialScale = max(meanRef.scale0,meanRef.scaleH);
            materialOK = meanRef.stable;
            for c = 1:size(cfg.centers,1)
                center = cfg.centers(c,:);
                q = field.evaluate(h,s,L,center);
                fine = field.evaluate(h,s/2,L,center);
                integral = field.evaluate(h,0,L,center);
                samplingScale = max(samplingScale,max(abs([q.real-fine.real, ...
                    q.real-integral.real,q.real0-fine.real0,q.real0-integral.real0])));
                fdScale = max(fdScale,q.fdBound);
                windowScale = max(windowScale,abs(integral.real0-meanRef.lambda0));
                materialScale = max(materialScale,q.gramScale+fine.gramScale ...
                    +integral.gramScale+meanRef.scale0);
                materialOK = materialOK && q.gramStable && fine.gramStable && integral.gramStable;
                if c==1, value=q.real; samples=q.samples; end
            end
            numericOK = materialOK && samplingScale<=samplingTarget ...
                && fdScale<=fdTarget && materialScale<=materialTarget;
            windowOK = numericOK && windowScale<=windowTarget;
            if windowOK, count=count+1; else, count=0; end
            postScale = samplingScale+fdScale+windowScale+materialScale;
            rows(end+1,:) = {mode.N,tau,sampleLevel,L,s,h,value,samplingScale, ...
                fdScale,windowScale,materialScale,postScale,numericOK,windowOK,count,meanRef.Q,false}; %#ok<AGROW>
            if fdScale<=fdTarget, break; end
            h = h*min(0.5,0.8*sqrt(fdTarget/fdScale));
            meanRef = field.mean(h);
            count = 0;
        end
        allSampling = allSampling && samplingScale<=samplingTarget;
        allMaterial = allMaterial && materialOK && materialScale<=materialTarget;
        if count>=cfg.confirmations+1
            supported = true;
            break;
        end
    end
    if supported || allSampling || ~allMaterial || sampleLevel==cfg.maxSamplingHalvings
        break;
    end
    s = s/2;
end
calibrationSeconds = toc(clockCalibration);
clockEvaluation = tic;
final = field.evaluate(h,s,L,cfg.centers(1,:));
evaluationSeconds = toc(clockEvaluation);
supported = supported && final.gramStable;
plan = [];
planSeconds = 0;
if supported
    clockPlan = tic;
    plannedLevels = levels(j-cfg.confirmations:j);
    plan = struct('dimension',cfg.dimension,'N',mode.N,'k',mode.k, ...
        'h',h,'s',s,'L',L,'levels',plannedLevels,'centers',cfg.centers, ...
        'field',field.exportPlan(h,s,plannedLevels,cfg.centers));
    planSeconds = toc(clockPlan);
    calibrationSeconds = calibrationSeconds+planSeconds;
end
out = struct('Setup',setupSeconds,'Calibrate',calibrationSeconds, ...
    'Evaluate',evaluationSeconds,'Total',0,'lambda',final.real, ...
    'h',h,'s',s,'L',L,'Samples',final.samples,'SamplingScale',samplingScale, ...
    'FDScale',fdScale,'WindowScale',windowScale,'MaterialScale',materialScale, ...
    'PostScale',postScale,'Supported',supported, ...
    'MeanRQ0',meanRef.lambda0,'MeanQ',meanRef.Q,'PlanSeconds',planSeconds, ...
    'CacheStats',field.stats());
trace = cell2table(rows,'VariableNames',{'N','Tau','SamplingLevel','L','s','h', ...
    'RealRQ','SamplingScale','FDScale','WindowScale','MaterialScale','PostScale', ...
    'NumericsOK','WindowOK','ConsecutiveWindows','MeanQ','Probe'});
out.Total = toc(clockTotal);
end
