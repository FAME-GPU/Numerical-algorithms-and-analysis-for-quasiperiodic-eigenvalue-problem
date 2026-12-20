function report=check_example2()
% Small numerical check, not a timing run: compare the finite-window Gram
% evaluation with explicit Fourier reconstruction and centered FD symbols.
cfg=e3_two_method_config(1);
cfg.Ngrid=2; cfg.eigsCounts=8;
cfg.repetitions=1;
rng(101,'twister');
anchors=e3_prepare_anchors(cfg);
[mode,~]=e3_projection_iterative(2,cfg,anchors{1});
assert(mode.solverFlag==0 && mode.algebraicResidual<cfg.solveTolerance, ...
    'The pilot PM eigenpair failed its algebraic check.');
field=e3_field(mode,cfg);
L=4; s=.125; h=.01;
value=field.evaluate(h,s,L,0);
count=2*round(L/s);
r=-L+((0:count-1)+.5)*s;
[i,j]=ndgrid(mode.n,mode.n);
q=(i(:)+mode.k(1))*cfg.p(1)+(j(:)+mode.k(2))*cfg.p(2);
phases=exp(1i*q*r);
u=mode.c.'*phases;
f=(mode.c.*(2*sin(q*h/2)/h).^2).'*phases;
epsilon=cfg.base1D.parent(cfg.p(1)*r,cfg.p(2)*r);
direct=real(sum(conj(u).*f))/sum(epsilon.*abs(u).^2);
difference=abs(direct-value.real);
assert(difference<5e-11,'The Gram and direct finite-window RQs disagree.');
report=table(mode.lambda,mode.algebraicResidual,direct,value.real,difference, ...
    'VariableNames',{'PM','AlgebraicResidual','DirectRQ','GramRQ','Difference'});
disp(report);
end
