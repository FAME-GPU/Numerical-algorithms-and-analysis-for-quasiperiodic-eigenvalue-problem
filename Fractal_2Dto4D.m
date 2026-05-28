clear; clc; close all;

%% Parameters
Pmat = [1,        sqrt(2);
       sqrt(3),  1;
       sqrt(5),  sqrt(7);
       sqrt(11), sqrt(13)];
eps0  = 8;
alpha = 1.2;
beta  = 1.0;
gamma = 0.8;
Efun4 = @(X1,X2,X3,X4) eps0 ...
    + alpha * (cos(X1) + cos(X2)) ...
    + beta  * (cos(X3) + cos(X4)) ...
    + gamma * cos((X1 + X3));


%% 2D supercell ----- fourier-pseudospectral 
q_sc = 26;
P_rat = round(Pmat * q_sc) / q_sc;
Lx = 2*pi*q_sc;
Ly = 2*pi*q_sc;

% discrete mesh
Nb_2D = 60;
dim2 = [Nb_2D, Nb_2D];
Ntot2 = prod(dim2);
x_2d = (0:Nb_2D-1) * (Lx / Nb_2D); 
y_2d = (0:Nb_2D-1) * (Ly / Nb_2D);
[X_2d, Y_2d] = ndgrid(x_2d, y_2d);
R = [X_2d(:), Y_2d(:)];
X = R * P_rat';
kappa_vec = Efun4(X(:,1), X(:,2), X(:,3), X(:,4));
kappa = reshape(kappa_vec, dim2);

num_k = 30;
nbands_super = 500;
k2d_max = pi / Lx;
kx_super = linspace(0, k2d_max, num_k);
bands_super = zeros(nbands_super, num_k);

gx = [0 : Nb_2D/2-1, -Nb_2D/2:-1] * (2*pi/Lx);
gy = [0 : Nb_2D/2-1, -Nb_2D/2:-1] * (2*pi/Ly);
[Gx, Gy] = ndgrid(gx, gy);
Gx = Gx(:); Gy = Gy(:);

im_B = @(v) reshape(fft2(kappa .* ifft2(reshape(v, dim2))), [], 1);

for ik = 1 : num_k
    time_super = tic;
    kx = kx_super(ik); ky = 0;
    k_bloch = [kx, ky];

    if norm(k_bloch) < 1e-14
        k_bloch = [1e-6, 1e-6];
    end

    Kx = Gx + k_bloch(1);
    Ky = Gy + k_bloch(2);
    A_diag_vec = Kx.^2 + Ky.^2;
    A_diag = spdiags(A_diag_vec, 0, Ntot2, Ntot2);

    opts.issym = true;
    opts.spdB = 1;
    [~, inv_ew2d] = eigs(im_B, Ntot2, A_diag, nbands_super, 'largestabs', opts);

    ewP = 1 ./ diag(inv_ew2d);
    eigenvalues_f = real(ewP);
    eigenvalues_f = sort(eigenvalues_f, 'ascend');
    bands_super(:, ik) = sqrt(abs(eigenvalues_f(1:nbands_super)));

    fprintf('ik = %3d / %3d, kx = %.3e, lowest omega = %.6e. Spend time: %.2f s.\n', ...
        ik, num_k, k_bloch(1), bands_super(1, ik), toc(time_super));
end



%%

% discrete mesh
a_4d = 2*pi;
Nb_4D = 16;
dim4 = [Nb_4D, Nb_4D, Nb_4D, Nb_4D];
Ntot4 = prod(dim4);
x_4d = (0:Nb_4D-1) / Nb_4D * a_4d;
[X1, X2, X3, X4] = ndgrid(x_4d, x_4d, x_4d, x_4d);
kappa_proj = Efun4(X1, X2, X3, X4);

% Bloch vector
num_k_proj = 500;
nbands_proj = 20;
k4d_max = pi / a_4d;
k_scan_proj = linspace(0, k4d_max, num_k_proj);
k_low_dim = [k_scan_proj; zeros(1, num_k_proj)];
bands_proj = zeros(nbands_proj, num_k_proj);

% reciprocal space
Gx = [0 : Nb_4D/2-1, -Nb_4D/2 : -1] * (2*pi/a_4d);
[G1, G2, G3, G4] = ndgrid(Gx, Gx, Gx, Gx);
G1 = G1(:); G2 = G2(:);  G3 = G3(:);  G4 = G4(:);
Gx4d = Pmat(1,1)*G1 + Pmat(2,1)*G2 + Pmat(3,1)*G3 + Pmat(4,1)*G4;
Gy4d = Pmat(1,2)*G1 + Pmat(2,2)*G2 + Pmat(3,2)*G3 + Pmat(4,2)*G4;

k_inv = [G1, G2, G3, G4];

im_B_proj = @(v) reshape(fftn(kappa_proj .* ifftn(reshape(v, dim4))), [], 1);

ev_cell = cell(num_k_proj, 1);
for ik = 1 : num_k_proj
    time_proj = tic;
    k_bloch = k_low_dim(:, ik);
    if norm(k_bloch) < 1e-14
        k_bloch = [1e-8, 1e-8];
    end

    Kx = Gx4d + k_bloch(1);
    Ky = Gy4d + k_bloch(2);
    A_diag_vec = Kx.^2 + Ky.^2;
    A_diag_proj = spdiags(A_diag_vec, 0, Ntot4, Ntot4);

    opts.issym = true;
    opts.spdB = 1;
    opts.isreal = false;
    [ev4d, inv_ew4d] = eigs(im_B_proj, Ntot4, A_diag_proj, nbands_proj, 'largestabs', opts);

    ewP = 1 ./ diag(inv_ew4d);
    eigenvalues_f = real(ewP);
    eigenvalues_f = sort(eigenvalues_f, 'ascend');
    bands_proj(:, ik) = sqrt(abs(eigenvalues_f(1:nbands_proj)));
    ev_cell{ik} = ev4d;

    fprintf('ik = %3d / %3d, kx = %.3e, lowest omega = %.6e. Spend time: %.2f s.\n', ...
        ik, num_k_proj, k_bloch(1), bands_proj(1, ik), toc(time_proj));
end

%% local ratio
Bloch_seq = 1 : num_k_proj;
ew_seq = 1 : nbands_proj;
len_bloch = length(Bloch_seq);
len_ew = length(ew_seq);
t2 = zeros(len_ew, len_bloch);

blockN = 2000;
N_2D = 100;
h_2D = 0.02;
Start_r = -(N_2D * h_2D) / 2;
mesh = Start_r + (0 : N_2D+1) * h_2D;
[R1, R2] = ndgrid(mesh, mesh);
r_ind = Start_r' + [R1(:), R2(:)];
[Rmid1, Rmid2] = ndgrid(mesh(2:end-1), mesh(2:end-1));
r_mid = Start_r' + [Rmid1(:), Rmid2(:)];
x_mid = r_mid * Pmat';
D1 = spdiags([1, -2, 1], 0:2, N_2D, N_2D+2) / h_2D^2;
I_sel = spdiags(ones(N_2D, 1), 1, N_2D, N_2D+2);
A1 = kron(I_sel, D1);
A2 = kron(D1, I_sel);
A_diff = -(A1 + A2);
e_h = Efun4(x_mid(:,1), x_mid(:,2), x_mid(:,3), x_mid(:,4));

xi_cell = cell(len_bloch, 1);
f_mat = zeros(len_ew, len_bloch);
for i = 1 : len_bloch
    time_k = tic;
    for j = 1 : len_ew
        if mod(j, 10) == 1
        time_ew = tic;
        end
        Bloch_sel = Bloch_seq(i);
        ew_select = ew_seq(j);
        bloch_k = k_low_dim(:, Bloch_sel);
        phi_hat = ev_cell{Bloch_sel}(:, ew_select);

        Pk = [Gx4d, Gy4d] + bloch_k';
        u_all = U_proj_ifft_vec_block(phi_hat, Pk, r_ind, blockN);

        u_mat = reshape(u_all, N_2D+2, N_2D+2);
        u_inter_mat = u_mat(2:end-1, 2:end-1);
        u_inter = u_inter_mat(:);

        lhs = A_diff * u_all;
        rhs = e_h .* u_inter;
        alpha_k = abs(lhs) ./ abs(rhs);

        total = sum(abs(u_inter.^2 .* e_h));
        Wei_vec = abs(u_inter.^2 .* e_h) / total;
        E_alpha = sum(Wei_vec .* alpha_k);
        t2(j, i) = E_alpha;

        if mod(j, 10) == 0
            fprintf('Pointwise ratio finished ew: %d/%d, Time %.2f s\n', j, len_ew, toc(time_ew));
        end

    end
    fprintf('Pointwise ratio finished k: %d/%d, Time %.2f s\n', i, len_bloch, toc(time_k));
end


%% =========================================================================
fig = figure('Position', [100, 100, 1000, 800]);
hold on; box on;

bz_width = k2d_max;
num_folds = ceil(k4d_max / bz_width);
sqt2 = sqrt(abs(t2));

for b = 1:nbands_super
    for n = 0:num_folds
        if mod(n, 2) == 0
            k_shifted = kx_super + n * bz_width;
        else
            k_shifted = (bz_width - kx_super) + n * bz_width;
        end
        plot(k_shifted, bands_super(b,:), '-', 'Color', [0.8 0.8 0.8], 'LineWidth', 2);
    end
end

for b = 1:nbands_proj
    plot(k_scan_proj, sqt2(b,:), 'b-', 'LineWidth', 1);
end
ax = gca;
set(ax, 'TickLabelInterpreter', 'latex');
ax.XTick = [0, k4d_max];
ax.XTickLabel = {'$\Gamma^{\prime}$', '$M^{\prime}$'};
ax.FontSize = 32;


xlabel('Wave Vector $k_{\|}$ ', 'Interpreter', 'latex', 'FontSize', 32);
ylabel('Frequency $\omega = \sqrt{\lambda}$', 'Interpreter', 'latex', 'FontSize', 32);

ylim([0, 0.06]);
xlim([0, k4d_max]);


%% local function
function u_sol = U_proj_ifft_vec_block(U_coef, Pk, X, blockN)
    if nargin < 4 || isempty(blockN)
        blockN = 1024;
    end

    N = size(X, 1);
    u_sol = zeros(N, 1, 'like', 1i);
    for s = 1 : blockN : N
        id = s:min(s + blockN - 1, N);
        phase_blk = X(id, :) * Pk.';
        u_sol(id) = exp(1i * phase_blk) * U_coef;
    end
    
end