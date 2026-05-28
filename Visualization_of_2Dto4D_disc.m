clear; clc; close all;

%% 4D discontinuous coefficient:

epsA = 1;
epsB = 12;
c0   = 1;

N = 90;
x = linspace(-pi, pi, N);
[X1, X2, X3] = meshgrid(x, x, x);

%% Colors
colorA = [0.35, 0.85, 0.95];   
colorB = [0.95, 0.78, 0.15];   
edgeColor = [0.10, 0.10, 0.10];

alphaA = 0.10;     
alphaB_pts = 0.35; 
alphaB_surf = 0.30; 
alphaI = 0.45;     
ds = 3;           

%% Figure
figure('Color','w','Position',[80,80,1350,850]);
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');

% Section 1: x4 = 0
nexttile;
plot_section_with_volume(X1, X2, X3, zeros(size(X1)), ...
    c0, colorA, colorB, edgeColor, ...
    alphaA, alphaB_pts, alphaB_surf, alphaI, ds, ...
    '$x_4=0$', [-35,25]);
ax = gca;
ax.Title.FontSize = 36;

% Section 2: x4 = pi/2
nexttile;
plot_section_with_volume( ...
    X1, X2, X3, (pi/2)*ones(size(X1)), ...
    c0, colorA, colorB, edgeColor, ...
    alphaA, alphaB_pts, alphaB_surf, alphaI, ds, ...
    '$x_4=\pi/2$', [-35,25]);
ax = gca;
ax.Title.FontSize = 36;



%% 2D projection
nGrid = 600;

Ed = @(x1,x2,x3,x4) epsA + (epsB-epsA) .* ...
    (cos(x1)+cos(x2)+cos(x3)+cos(x4) > c0);
P = [1,       sqrt(2);
    sqrt(3), 1;
    sqrt(5), sqrt(7);
    sqrt(11), sqrt(13) ];
Lr = 15;
r = linspace(-Lr, Lr, nGrid);
[R1, R2] = meshgrid(r, r);

X1q = P(1,1)*R1 + P(1,2)*R2;
X2q = P(2,1)*R1 + P(2,2)*R2;
X3q = P(3,1)*R1 + P(3,2)*R2;
X4q = P(4,1)*R1 + P(4,2)*R2;

E_quasi = Ed(X1q, X2q, X3q, X4q);

figure;
contourf(R1,R2,E_quasi,20, 'LineColor', 'none');
axis equal tight;
colormap([0.25 0.15 0.8;
          0.95 0.9 0.1]);
set(gca,'FontSize',18);
xlabel('$r_1$','Interpreter','latex','FontSize',32);
ylabel('$r_2$','Interpreter','latex','FontSize',32);

%%  Local functions
function plot_section_with_volume( ...
    X1, X2, X3, X4, c0, colorA, colorB, edgeColor, ...
    alphaA, alphaB_pts, alphaB_surf, alphaI, ds, ttl, viewAngle)

    Phi = cos(X1) + cos(X2) + cos(X3) + cos(X4);

    hold on;
    xmin = min(X1(:)); xmax = max(X1(:));
    ymin = min(X2(:)); ymax = max(X2(:));
    zmin = min(X3(:)); zmax = max(X3(:));

    draw_transparent_box(xmin, xmax, ymin, ymax, zmin, zmax, ...
        colorA, alphaA);
    maskB = Phi > c0;
    idx = 1:ds:size(X1,1);
    X1s = X1(idx,idx,idx);
    X2s = X2(idx,idx,idx);
    X3s = X3(idx,idx,idx);
    maskBs = maskB(idx,idx,idx);

    scatter3( X1s(maskBs), X2s(maskBs), X3s(maskBs), 18, ...
        'MarkerFaceColor', colorB, 'MarkerEdgeColor', 'none', ...
        'MarkerFaceAlpha', alphaB_pts);

    pS = patch(isosurface(X1, X2, X3, Phi, c0));

    if ~isempty(pS.Vertices)
        isonormals(X1, X2, X3, Phi, pS);
        set(pS, ...
            'FaceColor', colorB, ...
            'FaceAlpha', alphaB_surf, ...
            'EdgeColor', 'none');
    end
    pM = patch(isosurface(X1, X2, X3, Phi, c0));
    if ~isempty(pM.Vertices)
        set(pM, ...
            'FaceColor', 'none', ...
            'EdgeColor', edgeColor, ...
            'EdgeAlpha', alphaI, ...
            'LineWidth', 0.25);
    end
    draw_box_edges(xmin, xmax, ymin, ymax, zmin, zmax, [0.50 0.50 0.50], 0.55);
    % Plot settings
    axis equal;
    axis tight;
    axis off;
    view(viewAngle);
    camlight headlight;
    camlight left;
    lighting gouraud;
    title(ttl, 'Interpreter','latex', 'FontSize',32);

end


function draw_transparent_box(xmin, xmax, ymin, ymax, zmin, zmax, color, alphaVal)

    V = [ ...
        xmin ymin zmin;
        xmax ymin zmin;
        xmax ymax zmin;
        xmin ymax zmin;
        xmin ymin zmax;
        xmax ymin zmax;
        xmax ymax zmax;
        xmin ymax zmax];

    F = [ ...
        1 2 3 4;
        5 6 7 8;
        1 2 6 5;
        2 3 7 6;
        3 4 8 7;
        4 1 5 8];

    patch('Vertices', V, ...
          'Faces', F, ...
          'FaceColor', color, ...
          'FaceAlpha', alphaVal, ...
          'EdgeColor', 'none');

end


function draw_box_edges(xmin, xmax, ymin, ymax, zmin, zmax, edgeColor, edgeAlpha)

    V = [ ...
        xmin ymin zmin;
        xmax ymin zmin;
        xmax ymax zmin;
        xmin ymax zmin;
        xmin ymin zmax;
        xmax ymin zmax;
        xmax ymax zmax;
        xmin ymax zmax];

    E = [ ...
        1 2; 2 3; 3 4; 4 1;
        5 6; 6 7; 7 8; 8 5;
        1 5; 2 6; 3 7; 4 8];

    for i = 1:size(E,1)
        plot3( ...
            V(E(i,:),1), ...
            V(E(i,:),2), ...
            V(E(i,:),3), ...
            '-', ...
            'Color', [edgeColor, edgeAlpha], ...
            'LineWidth', 0.8);
    end

end