function cfg = example4_config_2d()
% Original Fractal_2Dto4D model and resolutions.
cfg.name = '2D';
cfg.dimension = 2;
cfg.parentDimension = 4;
cfg.seed = 1;
cfg.P = [1, sqrt(2); sqrt(3), 1; sqrt(5), sqrt(7); sqrt(11), sqrt(13)];
cfg.material = @(X) 8 + 1.2*(cos(X(:,1))+cos(X(:,2))) ...
    + cos(X(:,3))+cos(X(:,4))+0.8*cos(X(:,1)+X(:,3));

cfg.super.denominator = 26;
cfg.super.P = round(cfg.P*cfg.super.denominator)/cfg.super.denominator;
cfg.super.period = 2*pi*cfg.super.denominator;
cfg.super.grid = 60;
cfg.super.numK = 30;
cfg.super.bands = 500;
cfg.super.kMax = pi/cfg.super.period;

cfg.projection.grid = 16;
cfg.projection.numK = 500;
cfg.projection.bands = 20;
cfg.projection.kMax = 0.5;

% Preserve the actual coordinates in the original code, including its shift.
% Exterior grid: -2:0.02:0.02; interior grid: -1.98:0.02:0.
cfg.physical.count = 100;
cfg.physical.step = 0.02;
cfg.physical.first = -2;

cfg.plot.omegaMax = 0.06;
cfg.plot.pathEnd = 'M';
end
