clear; clc; close all;

%% parameters
P = [1, (sqrt(5) - 1) / 2];
k_num = 11;
n_eigs = 300;
N_base = 64;
dims = [N_base, N_base];
Ntot = prod(dims);
T = 2 * pi;
y_grid = (0 : N_base - 1)' * (T / N_base);
[Y1, Y2] = ndgrid(y_grid, y_grid);
wave_vec_array = [0.35; 0];
n_wave_vec = size(wave_vec_array, 2);

Efunc = @(y1, y2) cos(y1) + cos(y2) + 5;
Epsv = Efunc(Y1, Y2);

% frequency mesh
xi = [0:floor((N_base-1)/2), -floor(N_base/2):-1]' * (2*pi/T);
[Xi1, Xi2] = ndgrid(xi, xi);
k_inv_flat = [Xi1(:), Xi2(:)];

%% eigensolver
time_Pro = tic;
% left matrix
k_vec = wave_vec_array;
A_diag_vec = (P(1)*(k_vec(1) + Xi1) + P(2)*(k_vec(2) + Xi2)).^2;
A_diag = spdiags(A_diag_vec(:), 0, Ntot, Ntot);

% right matrix
applyOP = @(v) reshape(fft2(Epsv .* ifft2(reshape(v, dims))), [], 1);

opt.issym = 1;
opt.spdB = 1;
[evP, inv_ewP] = eigs(applyOP, Ntot, A_diag, n_eigs, 'largestabs', opt);

ewP = 1 ./ diag(inv_ewP);
freqP = sort(abs(real(ewP)));

fprintf('FFT-Accelerated PWM:, Time %.2f s\n', toc(time_Pro));


%% local ratio 
ew_seq = 200;


blockN = 10000;
N_1D = 400000;
h_1D = 0.001;
Start_r = -(N_1D * h_1D) / 2;
r_ind = Start_r + (0 : N_1D+1)' * h_1D;
r_mid = r_ind(2 : end - 1);
x_ind = r_ind * P;
x_mid = r_mid * P;
A_tmp = -spdiags([1, -2, 1], 0:2, N_1D, N_1D+2) / h_1D^2;
e_h = Efunc(x_mid(:,1), x_mid(:,2));

time_k = tic;
ew_select = ew_seq;
bloch_k = wave_vec_array;
phi_hat = evP(:, ew_select);
ew_2D = freqP(ew_select, :);

u_in = U_2D_ifft_vec_block(phi_hat, k_inv_flat, bloch_k, x_ind, blockN);

lhs = A_tmp * u_in;
rhs = e_h .* u_in(2 : end - 1);
alpha_k = abs(lhs) ./ abs(rhs);

total = sum(abs(u_in(2:end-1).^2 .* e_h));
E_alpha = sum(abs(u_in(2:end-1) .* (A_tmp * u_in))) / total;
t2 = E_alpha;


figure('Position', [100, 100, 800, 600])
hold on
plot(r_mid, alpha_k, '--bo', MarkerSize = 1, LineWidth=1);
yline(E_alpha, 'r', 'LineWidth', 2);
plot(NaN, NaN, 'r.', MarkerSize=0.01);
legend('$r_i = \frac{(A\mathbf{u})_i}{(E\mathbf{u})_i}$', ...
    '$E_\mathrm{p}\left[\{r_i\}_{i=0}^{N}\right] = 0.4921253$', '$\lambda^{(1)} = 0.4921254$', ...
    'FontSize', 24, 'Interpreter', 'latex');
axis([min(r_mid)*0.9, max(r_mid)*1.05, min(alpha_k), max(alpha_k)+0.5*(max(alpha_k)-min(alpha_k))])
ax = gca;
ax.FontSize = 20;
xlabel('$x_i$', 'FontSize', 24, 'Interpreter', 'latex');
ylabel('ratios', 'FontSize', 24, 'Interpreter', 'latex');
hold off


blockN = 10000;
N_1D = 80000;
h_1D = 0.01;
Start_r = -(N_1D * h_1D) / 2;
r_ind = Start_r + (0 : N_1D+1)' * h_1D;
x_ind = r_ind * P;
u_in = U_2D_ifft_vec_block(phi_hat, k_inv_flat, bloch_k, x_ind, blockN);

figure;
plot(r_ind, abs(u_in), 'r.', 'MarkerSize', 6);
grid on;
axis([min(r_ind), max(r_ind), min(abs(u_in))*0.99, max(abs(u_in))*1.03])
ax = gca;
ax.FontSize = 18;
xlabel('$r$', 'Interpreter', 'latex', 'FontSize', 32);
ylabel('$|u_{in}|$', 'Interpreter', 'latex', 'FontSize', 32);
legend('$|u_{in}|$', 'FontSize', 32, 'Interpreter', 'latex', 'Location', 'northwest');
title('Local 1D Projected Eigenvector', 'Interpreter', 'latex', 'FontSize',20)
h_inset = axes('Position', [0.65, 0.6, 0.22, 0.25]); 

plot(h_inset, r_ind, abs(u_in), 'b.', 'MarkerSize', 4); 

x_zoom_range = [-50, 50]; 
y_zoom_range = [0.57, 0.74]; 
axis(h_inset, [x_zoom_range, y_zoom_range]);
set(h_inset, 'YAxisLocation', 'right');

grid(h_inset, 'on');
set(h_inset, 'FontSize', 10); 
title(h_inset, 'Zoom-in', 'FontSize', 10, Interpreter='latex');

fprintf('Pointwise ratio finished Time %.2f s\n', toc(time_k));



%% ========================= local functiobn =========================
function u_sol = U_2D_ifft_vec_block(U_coef, k_inv, bloch_k, Y, blockN)
    if nargin < 5 || isempty(blockN)
        blockN = 4096;
    end

    N = size(Y, 1);
    u_sol = zeros(N, 1, 'like', 1i);

    k1 = k_inv(:,1) + bloch_k(1);
    k2 = k_inv(:,2) + bloch_k(2);

    for s = 1 : blockN : N
        id = s:min(s + blockN - 1, N);
        phase_blk = Y(id,1) * k1.' + Y(id,2) * k2.';
        u_sol(id) = exp(1i * phase_blk) * U_coef;
    end
end