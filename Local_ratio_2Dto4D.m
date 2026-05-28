clear; clc; close all;

%% 1. Parameters
P = [ 1.0, sqrt(2), sqrt(3), sqrt(5);
      sqrt(7), 1.0, 1/exp(1), exp(1) ];
k_num = 6;
n_eigs = 100;
           
N_base = 16;
dims = [N_base, N_base, N_base, N_base];
Ntot = prod(dims);

% 4D physical mesh
T = 2 * pi;
y_grid = (0 : N_base - 1)' * (T / N_base);
[Y1, Y2, Y3, Y4] = ndgrid(y_grid, y_grid, y_grid, y_grid);

wave_vec_array = [0.5; 0.2; 0; 0];
n_wave_vec = size(wave_vec_array, 2);


%% Spectral Method (4D)
Efunc = @(y1,y2,y3,y4) cos(y1) + cos(y2) + ...
        sin(y3) + sin(y4) + 10;
Epsv = Efunc(Y1, Y2, Y3, Y4);

xi = [0:floor((N_base-1)/2), -floor(N_base/2):-1]' * (2*pi/T);
[Xi1, Xi2, Xi3, Xi4] = ndgrid(xi, xi, xi, xi);
k_inv = [Xi1(:), Xi2(:), Xi3(:), Xi4(:)];

%% eigensolver

time_Pro = tic;
k_vec = wave_vec_array;
A_diag_vec = P * (k_vec + k_inv');
A_diag_vec = sum((A_diag_vec.^2), 1)';
A_diag = spdiags(A_diag_vec, 0, Ntot, Ntot);

applyM = @(v) reshape(fftn(Epsv .* ifftn(reshape(v, dims))), [], 1);

opt.issym = 1;
opt.spdB = 1;
opt.isreal = false;
[evP, inv_ewP] = eigs(applyM, Ntot, A_diag, n_eigs, 'largestabs', opt);

ewP = 1 ./ diag(inv_ewP);
[ew_sorted, idx] = sort(abs(real(ewP)));
freqP = ew_sorted;
fprintf('FFT-Discont PWM Time %.2f s\n', toc(time_Pro));


%% local ratio
ew_seq = 100;

blockN = 2000;
N_2D = 1000;
h_2D = 0.01;
Start_r = -(N_2D * h_2D) / 2;
mesh = Start_r + (0 : N_2D+1) * h_2D;
[R1, R2] = ndgrid(mesh, mesh);
r_ind = Start_r' + [R1(:), R2(:)];
[Rmid1, Rmid2] = ndgrid(mesh(2:end-1), mesh(2:end-1));
r_mid = Start_r' + [Rmid1(:), Rmid2(:)];
x_ind = r_ind * P;
x_mid = r_mid * P;
D1 = spdiags([1, -2, 1], 0:2, N_2D, N_2D+2) / h_2D^2;
I_sel = spdiags(ones(N_2D, 1), 1, N_2D, N_2D+2);
A1 = kron(I_sel, D1);
A2 = kron(D1, I_sel);
A_diff = -(A1 + A2);
e_h = Efunc(x_mid(:,1), x_mid(:,2), x_mid(:,3), x_mid(:,4));
y_vec = x_mid;
ee = cos(y_vec(:, 1)) + cos(y_vec(:, 2)) + ...
        sin(y_vec(:, 3)) + sin(y_vec(:, 4)) + 10;

time_k = tic;

ew_select = ew_seq;
bloch_k = wave_vec_array;
phi_hat = evP(:, ew_select);
ew_4D = freqP(ew_select);

u_all = U_4D_ifft_vec(phi_hat, k_inv, bloch_k, x_ind, blockN);
u_mat = reshape(u_all, N_2D+2, N_2D+2);
u_inter_mat = u_mat(2:end-1, 2:end-1);
u_inter = u_inter_mat(:);

lhs = A_diff * u_all;
rhs = e_h .* u_inter;
alpha_k = abs(lhs) ./ abs(rhs);

total = sum(abs(u_inter.^2 .* e_h));
Wei_vec = abs(u_inter.^2 .* e_h) / total;
E_alpha = sum(Wei_vec .* alpha_k);
t2 = E_alpha;

%% Local Rayleigh Quotients 3D plot
figure;
hold on;

surf(Rmid1, Rmid2, reshape(alpha_k, N_2D, N_2D));
shading interp;       
colormap(parula);     


E_plane = ones(size(Rmid1)) * E_alpha; 
h_plane = surf(Rmid1, Rmid2, E_plane, 'FaceColor', 'r', 'EdgeColor', 'none');
set(h_plane, 'FaceAlpha', 0.4); 

plot3(NaN, NaN, NaN, 'r.', 'MarkerSize', 10);

view(-37.5, 30);      
axis tight;           
grid on;
ax = gca;
ax.FontSize = 32;
set(ax, 'TickLabelInterpreter', 'latex');


xlabel('$x$', 'FontSize', 32, 'Interpreter', 'latex');
ylabel('$y$', 'FontSize', 32, 'Interpreter', 'latex');
zlabel('ratios', 'FontSize', 32, 'Interpreter', 'latex');


legend('$r_{ij} = \frac{(A\mathbf{u})_{ij}}{(E\mathbf{u})_{ij}}$', ...
    '$E_\mathrm{p}\left[\{r_{ij}\}_{i,j=0}^{N}\right] = 0.0549857$', ...
    '$\lambda_{\mathbf{k}} = 0.0549859$', ...
    'FontSize', 24, 'Interpreter', 'latex', 'Location', 'best');
hold off;


%% 3D view

blockN = 2000;
N_2D = 500;
h_2D = 0.1;
Start_r = -(N_2D * h_2D) / 2;
mesh = Start_r + (0 : N_2D+1) * h_2D;
[R1, R2] = ndgrid(mesh, mesh);
r_ind = Start_r' + [R1(:), R2(:)];
x_ind = r_ind * P;

ew_select = 43;
bloch_k = wave_vec_array;
phi_hat = evP(:, ew_select);
ew_4D = freqP(ew_select);

u_all = U_4D_ifft_vec(phi_hat, k_inv, bloch_k, x_ind, blockN);



view(-37.5, 30);      
axis tight;
grid on;

figure;
surf(R1, R2, abs(reshape(abs(u_all), N_2D+2, N_2D+2)));
shading interp;      
ax = gca;
ax.FontSize = 18;
colormap(parula);     
colorbar;        

set(gca, 'FontSize', 18, 'FontName', 'Times New Roman');
xlabel('$x$', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('$y$', 'Interpreter', 'latex', 'FontSize', 20);
zlabel('$\hat{u}(r_{ij})$', 'Interpreter', 'latex', 'FontSize', 20);

fprintf('Pointwise ratio finished  Time %.2f s\n', toc(time_k));

%% 2D view
figure;
surf(R1, R2, abs(reshape(abs(u_all), N_2D+2, N_2D+2)));
shading interp;
ax = gca;
ax.FontSize = 18;
colormap(parula);     
colorbar;
view(2)

set(gca, 'FontSize', 18, 'FontName', 'Times New Roman');
xlabel('$x$', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('$y$', 'Interpreter', 'latex', 'FontSize', 20);
zlabel('$\hat{u}(r_{ij})$', 'Interpreter', 'latex', 'FontSize', 20);

%% ========================= helper function =========================

function u_sol = U_4D_ifft_vec(U_coef, k_inv, bloch_k, Y, blockN)
    if nargin < 5 || isempty(blockN)
        blockN = 4096;
    end
    N = size(Y, 1);
    u_sol = zeros(N, 1, 'like', 1i);

    k1 = k_inv(:,1) + bloch_k(1);
    k2 = k_inv(:,2) + bloch_k(2);
    k3 = k_inv(:,3) + bloch_k(3);
    k4 = k_inv(:,4) + bloch_k(4);
    
    for s = 1 : blockN : N
        t1 = tic;
        id = s:min(s + blockN - 1, N);
        phase_blk = Y(id,1) * k1.' + Y(id,2) * k2.' + ...
            Y(id,3) * k3.' + Y(id,4) * k4.';
        u_sol(id) = exp(1i * phase_blk) * U_coef;
        fprintf('%d / %d  spend time %.2f s.\n', s, N, toc(t1));
    end
end
