function [u,f,f0,df] = sample_field(mode,x,h,cfg)
% Stable evaluation of the same centered FD stencil at arbitrary centers.
x = x(:);
n = mode.n;
C = reshape(mode.c,numel(n),numel(n));
[n1,n2] = ndgrid(n,n);
nu = cfg.p(1)*(n1+mode.k(1))+cfg.p(2)*(n2+mode.k(2));
E1 = exp(1i*cfg.p(1)*x*n');
E2 = exp(1i*cfg.p(2)*x*n');
phase = exp(1i*(cfg.p*mode.k)*x);
u = phase.*sum((E1*C).*E2,2);
f0 = phase.*sum((E1*(C.*nu.^2)).*E2,2);
if h==0
    df = zeros(size(u));
else
    z = h*nu;
    delta = (2*sin(z/2)/h).^2-nu.^2;
    small = abs(z)<0.1;
    t = z(small).^2;
    delta(small) = nu(small).^2.*t.*(-1/12 ...
        +t.*(1/360+t.*(-1/20160+t/1814400)));
    df = phase.*sum((E1*(C.*delta)).*E2,2);
end
f = f0+df;
end
