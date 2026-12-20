function cfg=e3_two_method_config(dimension)
% Parameters of the two-method cost study reported as manuscript Example 2.
assert(ismember(dimension,[1,2]),'Dimension must be 1 or 2.');
cfg.dimension=dimension;
cfg.p=[sqrt(2),sqrt(5)];
cfg.R=[1/sqrt(3),sqrt(2/3);-sqrt(2/3),1/sqrt(3)];
parent=@(x,y) 2+exp(.5*cos(x)+1.3*cos(y));
oneD=struct('p',cfg.p,'parent',parent,'epsilonMin',2+exp(-1.8), ...
    'epsilonMax',2+exp(1.8));
cfg.base1D=oneD;
cfg.base2D=struct('oneD',oneD,'pairParent',parent,'R',cfg.R);
cfg.k=[0;.5]; cfg.k4=[cfg.k;cfg.k];
cfg.state="B1-Upper";
cfg.massFactors=1;                 % Original PM: Q=2N only.
cfg.tolerances=10.^(-3:-1:-10);
cfg.Ngrid=2:7;
cfg.eigsCounts=[36,84,144,216,324,432];
cfg.repetitions=3*ones(size(cfg.Ngrid));
cfg.aspect=1.25;
cfg.centers=[0,0;50*sqrt(2),50*sqrt(3);50*sqrt(5),-50*sqrt(7)];
if dimension==1
    cfg.Ngrid=2:8;
    cfg.eigsCounts=2*cfg.Ngrid+4;
    cfg.repetitions=10*ones(size(cfg.Ngrid));
    cfg.aspect=1;
    cfg.centers=[0;50*sqrt(2);50*sqrt(5)];
end
cfg.clusterTolerance=2e-13;
cfg.solveTolerance=2e-12;
cfg.trackingTolerance=.5;
cfg.eigsTolerance=2e-13;
cfg.eigsMaxIterations=2000;
cfg.postL0=200; cfg.postS0=.02; cfg.postH0=1e-3;
cfg.maxWindowDoublings=28;
cfg.maxSamplingHalvings=9;
cfg.confirmations=2;
cfg.budgetSampling=.01; cfg.budgetFD=.01;
cfg.budgetWindow=.02; cfg.budgetMaterial=.01;
cfg.maxMaterialQ=512;
cfg.gramGrids=[32,64,128];
cfg.gramTolerance=2e-13;
cfg.gramCoefficientTolerance=1e-16;
here=fileparts(mfilename('fullpath'));
cfg.referenceFile=fullfile(here,'results','reference_checks','reference.csv');
end
