function out = e4_physical(V,waveNumbers,cfg,geometry)
% Centered FD on the original window, with reconstructed exterior values.
% Applying its Fourier symbol is exactly the rectangular FD stencil action.
h = cfg.physical.step;
epsilon = geometry.epsilon;
symbol = sum((2*sin(h*waveNumbers/2)/h).^2,2);
values = geometry.basis*[V,symbol.*V];
phase = exp(1i*geometry.points*(waveNumbers(1,:)-geometry.reciprocal(1,:)).');
bands = size(V,2);
u = phase.*values(:,1:bands);
f = phase.*values(:,bands+1:end);
D = sum(epsilon.*abs(u).^2,1);
rho = sum(conj(u).*f,1)./D;
out.real = real(rho).';
out.amplitude = (sum(abs(u).*abs(f),1)./D).';
out.imaginary = imag(rho).';
out.mass = D.';
out.residualReal = sqrt(sum(abs(f-epsilon.*u.*real(rho)).^2 ...
    ./epsilon,1)./D).';
out.u = u;
out.f = f;
out.epsilon = epsilon;
end
