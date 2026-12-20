function mode=phase_geometry(dimension,N,k,cfg)
n=(-N:N-1)'; m=2*N; [n1,n2]=ndgrid(n,n);
p=cfg.p(:);
if dimension==1
    qx=p(1)*(n1+k(1))+p(2)*(n2+k(2)); qy=[];
    nu2=qx.^2;
else
    pair=[n1(:),n2(:)];
    a=(pair+k(1:2).')*p; b=(pair+k(3:4).')*p;
    qx=cfg.R(1,1)*a+cfg.R(2,1)*b.';
    qy=cfg.R(1,2)*a+cfg.R(2,2)*b.';
    nu2=qx.^2+qy.^2;
end
mode=struct('dimension',dimension,'N',N,'n',n,'k',k, ...
    'qx',qx,'qy',qy,'nu2',nu2,'gridShape',m*ones(1,2*dimension));
end
