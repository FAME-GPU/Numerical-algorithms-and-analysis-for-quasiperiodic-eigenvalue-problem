function out = qp1_gram_window(mode,h,s,L,center,data,cfg)
% Exact midpoint summation of the retained field and FFT material expansion.
% s=0 gives the corresponding continuous-window integral.
[n1,n2] = ndgrid(mode.n,mode.n);
indices = [n1(:),n2(:)];
nu = (indices+mode.k(:)')*cfg.p(:);
differences = [reshape(n1(:)'-n1(:),[],1),reshape(n2(:)'-n2(:),[],1)];
[difference,~,lookup] = unique(differences,'rows');
lookup = reshape(lookup,numel(nu),numel(nu));
values = window_kernel(difference*cfg.p(:),L,center,s);
G = values(lookup);
G = (G+G')/2;
c = mode.c(:);
fieldMass = real(c'*G*c);
numerator0 = real(c'*G*(c.*nu.^2));
delta = fd_delta(nu,h);
numeratorDelta = real(c'*G*(c.*delta));
quotients = zeros(numel(data),2);
for j = 1:numel(data)
    integers1 = difference(:,1)+data(j).index(:,1)';
    integers2 = difference(:,2)+data(j).index(:,2)';
    frequency = cfg.p(1)*integers1+cfg.p(2)*integers2;
    values = window_kernel(frequency,L,center,s)*data(j).coeff;
    B = values(lookup);
    B = (B+B')/2;
    mass = real(c'*B*c);
    quotients(j,:) = [numerator0,numerator0+numeratorDelta]/mass;
end
fourth = sum(abs(c).*abs(nu).^4);
coefficient = fourth/(12*cfg.epsilonMin*sqrt(fieldMass));
out = struct('h',h,'s',s,'L',L,'center',center, ...
    'real',quotients(end,2),'real0',quotients(end,1), ...
    'fieldMass',fieldMass,'meanMass',mass, ...
    'fdCoefficient',coefficient,'fdBound',h^2*coefficient, ...
    'fdChange',abs(numeratorDelta/mass), ...
    'materialChange',max(abs(diff(quotients,1,1)),[],'all'));
end

function value = window_kernel(frequency,L,center,s)
phase = exp(1i*frequency*center);
if s==0
    value = phase.*sinx_over_x(frequency*L);
else
    count = 2*round(L/s);
    theta = frequency*s;
    turns = round(theta/(2*pi));
    wrapped = theta-2*pi*turns;
    aliasSign = 1-2*mod(turns*(count-1),2);
    value = phase.*aliasSign.*sinx_over_x(count*wrapped/2) ...
        ./sinx_over_x(wrapped/2);
end
end

function value = sinx_over_x(x)
value = ones(size(x));
small = abs(x)<1e-4;
t = x(small).^2;
value(small) = 1+t.*(-1/6+t.*(1/120-t/5040));
value(~small) = sin(x(~small))./x(~small);
end

function delta = fd_delta(nu,h)
if h==0
    delta = zeros(size(nu));
    return;
end
z = h*nu;
delta = (2*sin(z/2)/h).^2-nu.^2;
small = abs(z)<0.1;
t = z(small).^2;
delta(small) = nu(small).^2.*t.*(-1/12 ...
    +t.*(1/360+t.*(-1/20160+t/1814400)));
end
