clear; clc; close all;

%% parameters
theta = atan((sqrt(5) - 1) / 2);
Pmat = [cos(theta); sin(theta)];

eps0  = 2;
alpha = 0.5;
beta  = 1.3;

Efun2 = @(X1,X2) eps0 + exp(alpha * cos(X1) + beta * sin(X2));

%% 1D supercell ----- fourier-pseudospectral 
a_1d = 101;
Lx = 2 * pi * a_1d;

Nb_1D = 4000;
dim1 = Nb_1D;
Ntot1 = dim1;
x_1d = (0:Nb_1D-1) * (Lx / Nb_1D); 

X = x_1d' * Pmat';
kappa = Efun2(X(:,1), X(:,2));

num_k = 100;
nbands_super = 80;
k1d_max = pi / Lx;
kx_super = linspace(0, k1d_max, num_k);
bands_super = zeros(nbands_super, num_k);

% reciprocal space
gx = [0 : Nb_1D/2-1, -Nb_1D/2 : -1] * (2*pi/Lx);
Gx = gx(:);

im_B = @(v) reshape(fft(kappa .* ifft(v)), [], 1);

disp('[超晶胞法] 1D fourier-pseudospectral method ...');
for ik = 1 : num_k
    time_super = tic;
    kx = kx_super(ik);
    k_bloch = kx;
    
    if norm(k_bloch) < 1e-14
        k_bloch = 1e-6;
    end
    
    Kx = Gx + k_bloch;
    A_diag_vec = Kx.^2;
    A_diag = spdiags(A_diag_vec, 0, Ntot1, Ntot1);
    
    opts.issym = true;
    opts.spdB = 1;

    [~, inv_ew1d] = eigs(im_B, Ntot1, A_diag, nbands_super, 'largestreal', opts);
    
    ewP = 1 ./ diag(inv_ew1d);
    eigenvalues_f = real(ewP);
    eigenvalues_f = sort(eigenvalues_f, 'ascend');
    bands_super(:, ik) = sqrt(abs(eigenvalues_f(1:nbands_super)));
    fprintf('ik = %3d / %3d, kx = %.3e, lowest omega = %.6e. Spend time: %.2f s.\n', ...
        ik, num_k, k_bloch, bands_super(1, ik), toc(time_super));
end


%%
% discrete mesh
a_2d = 2 * pi;
Nb_2D = 40;
dim2 = [Nb_2D, Nb_2D];
Ntot2 = prod(dim2);
x_2d = (0:Nb_2D-1) / Nb_2D * a_2d;
[X1, X2] = ndgrid(x_2d, x_2d);
kappa_proj = Efun2(X1, X2);

num_k_proj = 200;
nbands_proj = 30;
k2d_max = pi / a_2d;
k_scan_proj = linspace(0, k2d_max, num_k_proj);
bands_proj = zeros(nbands_proj, num_k_proj);

% reciprocal space
Gx = [0 : Nb_2D/2-1, -Nb_2D/2 : -1] * (2*pi/a_2d);
[G1, G2] = ndgrid(Gx, Gx);
G1 = G1(:); G2 = G2(:);
Gx2d = Pmat(1)*G1 + Pmat(2)*G2;
k_inv = [G1, G2];

im_B_proj = @(v) reshape(fft2(kappa_proj .* ifft2(reshape(v, dim2))), [], 1);

ev_cell = cell(num_k_proj, 1);
for ik = 1 : num_k_proj
    time_proj = tic;
    k_bloch = k_scan_proj(ik);
    if norm(k_bloch) < 1e-14
        k_bloch = 1e-8;
    end
    
    % explicit scheme of left-hands diag Matrix A
    Kx = Gx2d + k_bloch;
    A_diag_vec = Kx.^2;
    A_diag_proj = spdiags(A_diag_vec, 0, Ntot2, Ntot2);

    opts.issym = false;
    [ev4D, inv_ew4D] = eigs(im_B_proj, Ntot2, A_diag_proj, nbands_proj, 'largestreal', opts);
  

    ewP = 1 ./ diag(inv_ew4D);
    eigenvalues_f = real(ewP);
    eigenvalues_f = sort(eigenvalues_f, 'ascend');
    bands_proj(:, ik) = sqrt(abs(eigenvalues_f(1:nbands_proj)));
    ev_cell{ik} = ev4D;

    fprintf('ik = %3d / %3d, kx = %.3e, lowest omega = %.6e. Spend time: %.2f s.\n', ...
        ik, num_k_proj, k_bloch(1), bands_proj(1, ik), toc(time_proj));
end


%% local Ratio
Bloch_seq = 1 : num_k_proj;
ew_seq = 1 : nbands_proj;
len_bloch = length(Bloch_seq);
len_ew = length(ew_seq);

t2 = zeros(len_ew, len_bloch);

blockN = 1000;
N_1D = 4000;

h_1D = 0.01;
r_ind = (0 : N_1D+1)' * h_1D;
r_mid = r_ind(2 : end - 1);
x_ind = r_ind * Pmat';
x_mid = r_mid * Pmat';
A_tmp = -spdiags([1, -2, 1], 0:2, N_1D, N_1D+2) / h_1D^2;

e_h = Efun2(x_mid(:,1), x_mid(:,2));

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
        bloch_k = k_scan_proj(Bloch_sel);
        phi_hat = ev_cell{Bloch_sel}(:, ew_select);

        t1 = tic;
        Pk = Gx2d + bloch_k;
        u_in = U_proj_ifft_vec_block(phi_hat, Pk, r_ind, blockN);

        lhs = A_tmp * u_in;
        rhs = e_h .* u_in(2 : end - 1);
        alpha_k = abs(lhs) ./ abs(rhs);

        total = sum(abs(u_in(2:end-1).^2 .* e_h));
        E_alpha = sum(abs(u_in(2:end-1) .* (A_tmp * u_in))) / total;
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

bz_width = k1d_max;
num_folds = ceil(k2d_max / bz_width);
sqt2 = sqrt(abs(t2));

for b = 1 : nbands_super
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
ax.XTick = [0, k2d_max]; 
ax.XTickLabel = {'$\Gamma^{\prime}$', '$X^{\prime}$'};
ax.FontSize = 32;
xlabel('wave vector $\mathbf{k}_{||}$', 'Interpreter', 'latex', 'FontSize', 32);
ylabel('Frequency $\omega = \sqrt{\lambda}$', 'Interpreter', 'latex', 'FontSize', 32);
ylim([0, 0.12])
xlim([0, k2d_max]);



%% local function

function u_sol = U_proj_ifft_vec_block(U_coef, Pk, X, blockN)
    if nargin < 4 || isempty(blockN)
        blockN = 4096;
    end
    N = size(X, 1);
    u_sol = zeros(N, 1, 'like', 1i);

    for s = 1 : blockN : N
        id = s:min(s + blockN - 1, N);
        phase_blk = X(id, :) * Pk.';
        u_sol(id) = exp(1i * phase_blk) * U_coef;
    end

end