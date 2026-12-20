function cfg=example1_config(caseName)
% Smooth two-frequency medium and the numerical settings used in Example 1.
if nargin>0
    assert(strcmp(caseName,'irrational_exp'),'This release contains only the paper medium.');
end
cfg.p=[sqrt(2),sqrt(5)];
cfg.parent=@(y1,y2)2+exp(0.5*cos(y1)+1.3*cos(y2));
cfg.epsilonMin=2+exp(-1.8);
cfg.epsilonMax=2+exp(1.8);
cfg.gamma=cfg.p(2)/cfg.p(1);
cfg.N=2:6;
cfg.k=[0,0.5;0.5,0];
cfg.axis=[2,1];
y=2*pi*(0:511)'/512;
E=cfg.parent(y,y');
cfg.targets=cfg.p([2,1]).^2/(4*mean(E(:)));
cfg.blockSize=8192;
cfg.meanReference.maxGrid=512;
cfg.meanReference.tolerance=1e-13;
cfg.meanReference.confirmations=2;
cfg.reference.minDenominator=20;
cfg.reference.maxDenominator=1500;
cfg.reference.targetTolerance=1e-9;
cfg.reference.odeTol=1e-11;
cfg.reference.tightTol=1e-13;
cfg.reference.rootTol=1e-13;
cfg.reference.maxStep=0.15;
cfg.reference.fitLengths=[4,5,6];
end
