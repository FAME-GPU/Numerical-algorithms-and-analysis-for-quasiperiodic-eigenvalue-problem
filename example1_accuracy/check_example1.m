function check_example1()
% Small PM and physical-space RQ checks independent of the reference solve.
cfg=example1_config('irrational_exp');
anchors=cell(1,2);
maxResidual=0;
for N=6:-1:2
    for group=1:2
        out=fft_projection(N,cfg.k(:,group),2*N,cfg);
        modes=select_edge_modes(out,cfg.targets(group),cfg.targets(group), ...
            cfg.axis(group),anchors{group},isempty(anchors{group}));
        assert(modes(1).lambda<modes(2).lambda,'The tracked branches are not ordered.');
        assert(out.fftCheck<1e-11,'FFT and dense mass actions disagree.');
        maxResidual=max([maxResidual,modes.algebraicResidual]);
        anchors{group}=modes;
    end
end
assert(maxResidual<1e-10,'PM residual check failed.');
data=qp1_window_data(cfg);
mode=anchors{1}(2);
gram=qp1_gram_window(mode,1e-3,0.01,4,sqrt(2),data,cfg);
direct=physical_window(mode,1e-3,0.01,4,sqrt(2),[],cfg);
oneChange=abs(gram.real-direct.real);
assert(oneChange<5e-11,'The 1D finite-sum/direct reconstruction check failed.');

cfg2=qp2_config(); cfg2.gramData=qp2_gram_data(cfg2);
k=cfg2.kPair(:,1);
out=qp2_projection(2,[k;k],4,cfg2);
mode2=qp2_select(out,kron(mode.c,mode.c),cfg2);
gram2=qp2_gram_window(mode2,1e-3,0.125,4,[0,0],cfg2);
direct2=qp2_window(mode2,1e-3,0.125,4,[0,0],[],cfg2);
twoChange=abs(gram2.real-direct2.real);
assert(twoChange<5e-11,'The 2D finite-sum/direct reconstruction check failed.');
fprintf('Example 1: maximum PM residual %.3e, 1D/2D Gram checks %.3e / %.3e.\n', ...
    maxResidual,oneChange,twoChange);
end
