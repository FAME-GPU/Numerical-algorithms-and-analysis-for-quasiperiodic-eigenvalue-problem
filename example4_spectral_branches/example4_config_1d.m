function cfg = example4_config_1d()
% Original Fractal_1Dto2D model and resolutions.
theta = atan((sqrt(5)-1)/2);
cfg.name = '1D';
cfg.dimension = 1;
cfg.parentDimension = 2;
cfg.P = [cos(theta);sin(theta)];
cfg.material = @(X) 2+exp(0.5*cos(X(:,1))+1.3*sin(X(:,2)));

cfg.super.grid = 4000;
cfg.super.period = 2*pi*101;
cfg.super.kMax = pi/cfg.super.period;
cfg.super.numK = 100;
cfg.super.bands = 80;
cfg.super.P = cfg.P;

cfg.projection.grid = 40;
cfg.projection.numK = 200;
cfg.projection.bands = 30;
cfg.projection.kMax = 0.5;

cfg.physical.count = 4000;
cfg.physical.step = 0.01;
cfg.physical.first = 0;
cfg.plot.omegaMax = 0.12;
cfg.plot.pathEnd = 'X';
cfg.seed = 1;
end
