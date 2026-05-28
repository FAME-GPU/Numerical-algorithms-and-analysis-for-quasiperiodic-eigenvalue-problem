clear; clc; close all;

%% Parameters

p1 = 1;
p2 = (sqrt(5)-1)/2;

%% ============================================================
% Part I:
% 2D periodic function on T^2

N2 = 400;
x = linspace(0, 2*pi, N2);
[X1, X2] = meshgrid(x, x);
E2D = cos(X1) + cos(X2) + 5;

%% ============================================================
% Part II:
% 1D quasiperiodic projection

Nr = 4000;
r = linspace(-80, 80, Nr);
E1D = cos(p1*r) + cos(p2*r) + 5;


%% figure for 2D periodic function

imagesc(x,x,E2D);
axis image xy;
colormap(parula);
colorbar;
xlabel('$x_1$', 'Interpreter','latex', 'FontSize',24);
ylabel('$x_2$', 'Interpreter','latex', 'FontSize',24);
set(gca, 'FontSize',24, 'LineWidth',1.5);

% Add projection trajectory
hold on;
rline = linspace(0, 80, 6000);
x1line = mod(p1*rline, 2*pi);
x2line = mod(p2*rline, 2*pi);
plot(x1line, x2line, 'w.', 'LineWidth',1.2);

%% figure for 1D quasiperiodic function with colormap

figure
surface([r; r], [E1D; E1D], zeros(2,length(r)), [E1D; E1D], ...
        'FaceColor','none', 'EdgeColor','interp', 'LineWidth',2);
colormap(parula);

xlabel('$r$', 'Interpreter','latex', 'FontSize',24);
ylabel('$\varepsilon(r)$', 'Interpreter','latex', 'FontSize',24);
xlim([-80,80]);
set(gca, 'FontSize',24, 'LineWidth',1.5);
grid on;
box on;