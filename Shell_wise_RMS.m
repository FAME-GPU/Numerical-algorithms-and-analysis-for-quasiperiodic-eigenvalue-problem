clear; clc; close all;

%% Parameters
P = [ 1.0, sqrt(3), sqrt(5), sqrt(11);
      sqrt(2), 1.0, sqrt(7), sqrt(13)];
           
N_base = 24;                         
dims = [N_base, N_base, N_base, N_base];
Ntot = prod(dims);

T = 2 * pi;
y_grid = (0 : N_base - 1)' * (T / N_base);
[Y1, Y2, Y3, Y4] = ndgrid(y_grid, y_grid, y_grid, y_grid);

xi = [0:floor((N_base-1)/2), -floor(N_base/2):-1]' * (2*pi/T);
[Xi1, Xi2, Xi3, Xi4] = ndgrid(xi, xi, xi, xi);
k_inv = [Xi1(:), Xi2(:), Xi3(:), Xi4(:)];

%% difference permittivity
N_func = 5;
Epsv_cell = cell(N_func, 1);

% Continuous
Epsv_s = exp(0.3*cos(Y1) + 0.2*sin(Y2)) + 0.2*cos(Y3) -0.3*sin(Y4) + 4;
Epsv_cell{1} = Epsv_s;

% Discontinuous
epsA = 1;
epsB = 12;
c0 = 1.0;
Phi = cos(Y1) + cos(Y2) + cos(Y3) + cos(Y4);
Epsv_d = epsA * ones(size(Phi));
Epsv_d(Phi > c0) = epsB;
Epsv_cell{2} = Epsv_d;
d = Phi - c0;

tau_list = [0.02, 0.04, 0.08];
Epsv_tau_cell = cell(length(tau_list), 1);
for it = 1:length(tau_list)
    tau = tau_list(it);
    Epsv_cell{it + 2} = (epsA + epsB)/2 ...
                      + (epsB - epsA)/2 * tanh(d / tau);
end

A_rms_E = zeros(N_base/2+1, N_func);
shell_energyE = zeros(N_base/2+1, N_func);

for f_iter = 1 : N_func
    Epsv_sel = Epsv_cell{f_iter};
    Ehat = fftn(Epsv_sel) / Ntot;
    [q_list_E, A_rms_E(:, f_iter)] = shell_rms_4d_fftorder(Ehat);
end


%% Figure 1: Fourier shell-wise RMS amplitude of permittivity

 hold on;
figure('Position', [100, 100, 800, 600]);
semilogy(q_list_E, A_rms_E(:,1), '-o', 'LineWidth', 1.5, 'Color', [0, 0.447, 0.741]);
semilogy(q_list_E, A_rms_E(:,2), '-s', 'LineWidth', 1.5, 'Color', [0.850, 0.325, 0.098]);
semilogy(q_list_E, A_rms_E(:,3), '-^', 'LineWidth', 1.5, 'Color', [0.929, 0.694, 0.125]);
semilogy(q_list_E, A_rms_E(:,4), '-^', 'LineWidth', 1.5, 'Color', [0.494, 0.184, 0.556]);
semilogy(q_list_E, A_rms_E(:,5), '-^', 'LineWidth', 1.5, 'Color', [0.466, 0.674, 0.188]);
grid on;
box on;

xlabel('$q = \|\xi\|_\infty$', ...
    'Interpreter', 'latex', 'FontSize', 20);

ylabel('$A_q^{\mathrm{rms}}(\mathcal{E})$', ...
    'Interpreter', 'latex', 'FontSize', 20);

lgd1 = legend({ ...
    'Smooth', ...
    'Discontinuous', ...
    '$\tau = 0.02$', ...
    '$\tau = 0.04$', ...
    '$\tau = 0.08$'}, ...
    'Interpreter', 'latex', ...
    'Location', 'east');
set(lgd1, 'Box', 'on');

ydata_E = A_rms_E(:);
ydata_E = ydata_E(isfinite(ydata_E) & ydata_E > 0);
ylim([min(ydata_E)*0.7, max(ydata_E)*1.3]);
set(gca, 'FontSize', 18);

% ---------------- inset: high-frequency tail ----------------
ax_inset1 = axes('Position', [0.18 0.18 0.30 0.28]);
hold(ax_inset1, 'on');
tail_id_E = q_list_E >= floor(max(q_list_E) * 0.7);
semilogy(ax_inset1, ...
    q_list_E(tail_id_E), A_rms_E(tail_id_E,2), ...
    '-s', 'LineWidth', 1.2, 'Color', [0.850, 0.325, 0.098]);
semilogy(ax_inset1, ...
        q_list_E(tail_id_E), A_rms_E(tail_id_E,3), ...
        '-^', 'LineWidth', 1.2, 'Color', [0.929, 0.694, 0.125]);
semilogy(ax_inset1, ...
        q_list_E(tail_id_E), A_rms_E(tail_id_E,4), ...
        '-^', 'LineWidth', 1.2, 'Color', [0.494, 0.184, 0.556]);
semilogy(ax_inset1, ...
        q_list_E(tail_id_E), A_rms_E(tail_id_E,5), ...
        '-^', 'LineWidth', 1.2, 'Color', [0.466, 0.674, 0.188]);
grid(ax_inset1, 'on');
box(ax_inset1, 'on');
title(ax_inset1, 'High-freq tail', 'FontSize', 16);
set(ax_inset1, 'FontSize', 14);

%% help function
function [q_list, A_rms] = shell_rms_4d_fftorder(Chat)

    if ndims(Chat) ~= 4
        error('Input Chat must be a 4D array.');
    end
    sz = size(Chat);
    if any(mod(sz,2) ~= 0)
        error('Each dimension must have even length.');
    end

    % -------------------- FFT frequencies --------------------
    k1 = fftfreq_even(sz(1));
    k2 = fftfreq_even(sz(2));
    k3 = fftfreq_even(sz(3));
    k4 = fftfreq_even(sz(4));
    [K1,K2,K3,K4] = ndgrid(k1,k2,k3,k4);

    % q = ||xi||_inf
    Q = max(abs(K1), max(abs(K2), max(abs(K3), abs(K4))));
    qmax = max(Q(:));
    q_list = (0:qmax).';

    % -------------------- initialize --------------------
    A_rms       = zeros(qmax+1,1);
    shell_energy = zeros(qmax+1,1);
    coeff_abs2 = abs(Chat).^2;
    % -------------------- shell statistics --------------------
    for q = 0 : qmax
        mask = (Q == q);
        vals = coeff_abs2(mask);
        shell_energy(q+1) = sum(vals);
        A_rms(q+1) = sqrt(mean(vals));
    end
end

function k = fftfreq_even(M)
    if mod(M, 2) ~= 0
        error('M must be even.');
    end

    k = [0:(M/2-1), -M/2:-1];
end