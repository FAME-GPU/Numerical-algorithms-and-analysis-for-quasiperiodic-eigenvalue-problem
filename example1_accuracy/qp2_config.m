function cfg=qp2_config()
% Rotated additive medium, with four retained Fourier coordinates.
cfg.oneD=example1_config('irrational_exp');
cfg.p=cfg.oneD.p;
cfg.pairParent=cfg.oneD.parent;
cfg.R=[1/sqrt(3),sqrt(2/3);-sqrt(2/3),1/sqrt(3)];
cfg.P=[cfg.p(1)*cfg.R(1,:);cfg.p(2)*cfg.R(1,:); ...
    cfg.p(1)*cfg.R(2,:);cfg.p(2)*cfg.R(2,:)];
cfg.N=2:5;
cfg.kPair=cfg.oneD.k;
cfg.axis=cfg.oneD.axis;
cfg.clusterTolerance=1e-10;
cfg.aspect=1.25;
cfg.blockRows=64;
cfg.gramGrids=[32,64,128];
cfg.gramCoefficientTolerance=1e-15;
cfg.gramTolerance=1e-12;
cfg.meanGrids=[32,64,128];
cfg.meanTolerance=1e-12;
end
