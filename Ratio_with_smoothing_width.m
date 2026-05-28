clear; clc; close all;
%% 1. Parameters
P = [ 1.0, sqrt(3), sqrt(5), sqrt(11);
      sqrt(2), 1.0, sqrt(7), sqrt(13)];
n_eigs = 40;
N_base = 20;
dims = [N_base, N_base, N_base, N_base];
Ntot = prod(dims);
T = 2*pi;
cont = 2*pi/T;
y_grid = (0 : N_base - 1)' * (T / N_base);
[Y1, Y2, Y3, Y4] = ndgrid(y_grid, y_grid, y_grid, y_grid);

xi = [0:floor((N_base-1)/2), -floor(N_base/2):-1]' * (2*pi/T);
[Xi1, Xi2, Xi3, Xi4] = ndgrid(xi, xi, xi, xi);
k_inv = [Xi1(:), Xi2(:), Xi3(:), Xi4(:)];

%% difference permittivity
wid_list = [0 : 0.02 : 0.1, 0.2, 0.3];
N_func = length(wid_list);

epsA = 1;
epsB = 12;
c0 = 1.0;
Phi = cos(cont*Y1) + cos(cont*Y2) + cos(cont*Y3) + cos(cont*Y4);
d = Phi - c0;

freqP = zeros(n_eigs, N_func);
E_alpha = zeros(N_func, 1);
Err_lr = zeros(N_func, 1);
ew_out = zeros(N_func, 1);
for wid_iter = 1 : N_func
    time_Pro = tic;

    tau = wid_list(wid_iter);
    if tau == 0
        Epsv_tau = epsA + (epsB-epsA) .* (d > c0);
    else
        Epsv_tau = (epsA + epsB)/2 ...
                      + (epsB - epsA)/2 * tanh(d / tau);
    end
    ev_cell = cell(N_func, 1);
    
    k_vec = [0.35, 0.2, 0.1, 0.5]';
    A_diag_vec = P * (k_vec + k_inv');
    A_diag_vec = sum((A_diag_vec.^2), 1)';
    A_diag = spdiags(A_diag_vec, 0, Ntot, Ntot);

    applyM = @(v) reshape(fftn(Epsv_tau .* ifftn(reshape(v, dims))), [], 1);

    opt.issym = 1;
    opt.spdB = 1;
    opt.isreal = false;
    [evP, inv_ewP] = eigs(applyM, Ntot, A_diag, n_eigs, 'largestabs', opt);

    fprintf('FFT-Discont PWM: k %d/%d, Time %.2f s\n', wid_iter, N_func, toc(time_Pro));
    time_diff = tic;

    ewP = 1 ./ diag(inv_ewP);
    [ew_sorted, idx] = sort(abs(real(ewP)));
    freqP(:, wid_iter) = ew_sorted;
    ev_cell{wid_iter} = evP(:, idx);

    blockN = 1000;
    N_2D = 100;
    h_2D = 0.1;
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
    
    Phi_h = cos(cont*x_mid(:,1)) + cos(cont*x_mid(:,2)) + ...
        cos(cont*x_mid(:,3)) + cos(cont*x_mid(:,4));
    e_h = epsA + (epsB-epsA) .* (Phi_h > c0);

    ev_sel = 30;
    phi_hat = ev_cell{wid_iter}(:, ev_sel);
    ew_4D = freqP(ev_sel, wid_iter);
    ew_out(wid_iter, 1) = ew_4D;

    u_all = U_4D_ifft_vec(phi_hat, k_inv, k_vec, x_ind, blockN);
    u_mat = reshape(u_all, N_2D+2, N_2D+2);
    u_inter_mat = u_mat(2:end-1, 2:end-1);
    u_inter = u_inter_mat(:);
        
    lhs = A_diff * u_all;
    rhs = e_h .* u_inter;
    alpha_k = abs(lhs) ./ abs(rhs);
    total = sum(abs(u_inter).^2 .* e_h);
    Wei_vec = abs(u_inter).^2 .* e_h / total;
    lam_hat = sum(Wei_vec .* alpha_k);
    E_alpha(wid_iter) = lam_hat;
    Err_lr(wid_iter) = sqrt(sum( Wei_vec .* (alpha_k - lam_hat).^2));
    fprintf('Difference scheme: k %d/%d, Time %.2f s\n', wid_iter, N_func, toc(time_diff));
end

%% 
bias = Err_lr;

x_all = 1:numel(wid_list);
x_main = 2:numel(wid_list);
figure('Color','w','Position',[200,200,900,620]);

% Main plot: smoothed cases only
yyaxis left
p1 = semilogy(x_main, ew_out(x_main), 'b-o', ...
    'LineWidth', 2, 'MarkerSize', 8); 
hold on;

p2 = semilogy(x_main, E_alpha(x_main), 'b-.', ...
    'LineWidth', 2, 'MarkerSize', 8);
width = max(ew_out(x_main)) - min(ew_out(x_main));
ylim([min(ew_out(x_main))-0.2*width, max(ew_out(x_main))*1.03])
ylabel('Eigenvalue estimator', ...
    'Interpreter','latex', 'FontSize',22);

yyaxis right
p3 = plot(x_main, bias(x_main), 'r-s', ...
    'LineWidth', 2, 'MarkerSize', 8);

ylabel('$\sigma_{RQ}(\tau)$', ...
    'Interpreter','latex', 'FontSize',20);

xlabel('Smoothing width $\tau$', ...
    'Interpreter','latex', 'FontSize',20);

xticks(x_main);
xticklabels({'$0.02$','$0.04$','$0.06$','$0.08$','$0.1$','$0.2$','$0.3$'});
set(gca,'TickLabelInterpreter','latex');

legend([p1,p2,p3], ...
    {'$\widetilde{\lambda}_{\tau}$', ...
     '$\widehat{\lambda}_{\tau}^{\mathrm{disc}}$', ...
     '$\sigma_{RQ}(\tau)$'}, ...
    'Interpreter','latex', ...
    'FontSize',18, ...
    'Location','best');

set(gca,'FontSize',24,'LineWidth',1.5);
grid on;
box on;

ax = gca;
ax.YAxis(1).Color = 'b'; 
ax.YAxis(2).Color = 'r';

% Inset: include the discontinuous point
axInset = axes('Position',[0.24 0.62 0.3 0.25]);
box on; hold on;
plot(x_all(1:4), ew_out(1:4), 'b-o', ...
    'LineWidth', 1.5, 'MarkerSize', 5);
plot(x_all(1:4), E_alpha(1:4), 'b-.', ...
    'LineWidth', 1.5, 'MarkerSize', 6);
xline(1,'--','Color',[0.3 0.3 0.3],'LineWidth',1.0);
xticks(x_all(1:4));
xticklabels({'disc','$0.02$','$0.04$','$0.06$'});
set(gca,'TickLabelInterpreter','latex');
title('Including discontinuous case', ...
    'Interpreter','latex', 'FontSize',16);
set(gca,'FontSize',16,'LineWidth',1.0);
grid on;


%% local function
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
        id = s:min(s + blockN - 1, N);
        phase_blk = Y(id,1) * k1.' + Y(id,2) * k2.' + ...
            Y(id,3) * k3.' + Y(id,4) * k4.';
        u_sol(id) = exp(1i * phase_blk) * U_coef;
    end
end
