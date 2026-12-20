function run_data_1d(Nvalues)
% Extended accuracy comparison and three disjoint-window RQ estimates.
root = fileparts(mfilename('fullpath'));
cfg = example1_config('irrational_exp');
cfg.N = 2:6;
if nargin>0, cfg.N=sort(unique(Nvalues(:)')); end
validateattributes(cfg.N,{'numeric'},{'integer','positive','nonempty'});
resultDir = fullfile(root,'computed');
detailDir = fullfile(root,'generated','1d');
if ~isfolder(resultDir), mkdir(resultDir); end
if ~isfolder(detailDir), mkdir(detailDir); end
referenceFile=example1_reference_file('reference.csv');
fprintf('1D reference input: %s\n',referenceFile);
ref = readtable(referenceFile, ...
    'TextType','string');
data = qp1_window_data(cfg);
save(fullfile(detailDir,'settings.mat'),'cfg');
accuracyRows = cell(0,9);
comparisonRows = cell(0,8);
windowRows = cell(0,12);
summaryRows = cell(0,13);
checkRows = cell(0,6);
historyRows = cell(0,9);
anchors = cell(1,2);
edgeNames = ["Lower","Upper"];
for N = sort(cfg.N,'descend')
    for gap = 1:2
        references = ref(ref.Gap==gap,:);
        pm = fft_projection(N,cfg.k(:,gap),2*N,cfg);
        modes = select_edge_modes(pm,mean(references.Value),cfg.targets(gap), ...
            cfg.axis(gap),anchors{gap},isempty(anchors{gap}));
        for side = 1:2
            mode = modes(side);
            edge = edgeNames(side);
            r = references(references.Edge==edge,:);
            pmError = abs(mode.lambda-r.Value);
            tolerance = max(2e-11,min(1e-9,0.01*pmError));
            [meanRef,meanTrace] = mean_reference(mode,cfg);
            probe = qp1_gram_window(mode,0,0.01,12800,0,data,cfg);
            h = min(1e-4,sqrt(1e-13/probe.fdCoefficient));
            meanRQh = meanRef.lambda0+sum(meanRef.weights.*fd_delta(meanRef.nu,h))/meanRef.mass;
            previous = NaN(3,1);
            for L = 12800*2.^(0:18)
                centers = [0,3*L+sqrt(2),-3*L-sqrt(5)];
                values = zeros(3,1);
                q = struct([]);
                for window = 1:3
                    sample = qp1_gram_window(mode,h,0.01,L,centers(window),data,cfg);
                    if window==1, q=sample; else, q(window)=sample; end %#ok<AGROW>
                    values(window) = q(window).real;
                end
                spread = max(values)-min(values);
                meanDistance = max(abs(values-meanRQh));
                enlargement = max(abs(values-previous));
                historyRows(end+1,:) = {N,gap,edge,L,tolerance,spread,meanDistance, ...
                    enlargement,max([q.materialChange])}; %#ok<AGROW>
                if spread<=2*tolerance && meanDistance<=tolerance ...
                        && enlargement<=2*tolerance
                    break;
                end
                previous = values;
            end
            samplingChange = zeros(3,1);
            integrationChange = zeros(3,1);
            for window = 1:3
                finer = qp1_gram_window(mode,h,0.005,L,centers(window),data,cfg);
                integral = qp1_gram_window(mode,h,0,L,centers(window),data,cfg);
                samplingChange(window) = abs(finer.real-q(window).real);
                integrationChange(window) = abs(integral.real-q(window).real);
                windowRows(end+1,:) = {N,gap,edge,window,L,centers(window),0.01,h, ...
                    q(window).real,samplingChange(window),q(window).fdBound, ...
                    q(window).materialChange}; %#ok<AGROW>
            end
            direct = physical_window(mode,h,0.01,4,sqrt(2),[],cfg);
            gram = qp1_gram_window(mode,h,0.01,4,sqrt(2),data,cfg);
            crossChange = abs(direct.real-gram.real);
            rq = values(1);
            rqError = abs(rq-r.Value);
            gain = pmError-rqError;
            status = "unresolved";
            if gain>2*r.EmpiricalResolution, status="Real lower"; end
            if gain<-2*r.EmpiricalResolution, status="PM lower"; end
            supported = gain>2*r.EmpiricalResolution+2*tolerance;
            accuracyRows(end+1,:) = {N,gap,edge,pmError,rqError,pmError/rqError, ...
                r.EmpiricalResolution,status,supported}; %#ok<AGROW>
            comparisonRows(end+1,:) = {N,gap,edge,mode.lambda,rq, ...
                r.Value,pmError,rqError}; %#ok<AGROW>
            summaryRows(end+1,:) = {N,gap,edge,3,L,0.01,h,spread, ...
                max(samplingChange),max(integrationChange),max([q.fdBound]), ...
                max([q.materialChange]),meanDistance}; %#ok<AGROW>
            checkRows(end+1,:) = {N,gap,edge,mode.algebraicResidual, ...
                pm.fftCheck,crossChange}; %#ok<AGROW>
            save(fullfile(detailDir,sprintf('mode_N%d_B%d_%s.mat',N,gap,edge)), ...
                'mode','meanRef','meanTrace');
            fprintf('1D N=%d B%d-%s: PM %.4e, RQ %.4e, L=%g, spread %.3e\n', ...
                N,gap,edge,pmError,rqError,L,spread);
        end
        anchors{gap} = modes;
    end
end
accuracy = cell2table(accuracyRows,'VariableNames',{'N','Gap','Edge','PMError', ...
    'RealError','ImprovementFactor','ReferenceScale','Comparison','GainSupported'});
comparisons = cell2table(comparisonRows,'VariableNames',{'N','Gap','Edge','PM','RealRQ', ...
    'Reference','PMError','RealError'});
windows = cell2table(windowRows,'VariableNames',{'N','Gap','Edge','Window','L','Center', ...
    's','h','RealRQ','SamplingChange','FDBound','MaterialChange'});
summary = cell2table(summaryRows,'VariableNames',{'N','Gap','Edge','Windows','L','s','h', ...
    'MaxWindowDifference','MaxSamplingChange','MaxIntegralDifference','MaxFDBound', ...
    'MaxMaterialChange','MaxMeanDistance'});
checks = cell2table(checkRows,'VariableNames',{'N','Gap','Edge','PMAlgebraicResidual', ...
    'PMFFTCheck','DirectGramChange'});
history = cell2table(historyRows,'VariableNames',{'N','Gap','Edge','L','Tolerance', ...
    'WindowSpread','MeanDistance','EnlargementChange','MaterialChange'});
writetable(sortrows(accuracy,{'Gap','Edge','N'}),fullfile(detailDir,'accuracy.csv'));
writetable(sortrows(comparisons,{'Gap','Edge','N'}),fullfile(resultDir,'accuracy_1d.csv'));
writetable(sortrows(windows,{'Gap','Edge','N','Window'}),fullfile(resultDir,'window_values_1d.csv'));
writetable(sortrows(summary,{'Gap','Edge','N'}),fullfile(resultDir,'window_summary_1d.csv'));
writetable(checks,fullfile(detailDir,'checks.csv'));
writetable(history,fullfile(detailDir,'window_history.csv'));
fprintf('1D largest three-window difference: %.8e\n',max(summary.MaxWindowDifference));
end

function delta = fd_delta(nu,h)
z = h*nu;
delta = (2*sin(z/2)/h).^2-nu.^2;
small = abs(z)<0.1;
t = z(small).^2;
delta(small) = nu(small).^2.*t.*(-1/12 ...
    +t.*(1/360+t.*(-1/20160+t/1814400)));
end
