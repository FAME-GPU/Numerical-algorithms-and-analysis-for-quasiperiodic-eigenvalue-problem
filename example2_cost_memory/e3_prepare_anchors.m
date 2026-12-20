function [anchors,preparation] = e3_prepare_anchors(cfg)
% Identical analytic odd Bragg signatures; preparation never solves a GEVP.
anchors = cell(numel(cfg.Ngrid),numel(cfg.massFactors));
rows = cell(0,7);
for ni = 1:numel(cfg.Ngrid)
    N = cfg.Ngrid(ni);
    for fi = 1:numel(cfg.massFactors)
        factor = cfg.massFactors(fi);
        clockBranch = tic;
        n = (-N:N-1)';
        [n1,n2] = ndgrid(n,n);
        one = zeros(numel(n1),1);
        one(n1(:)==0 & n2(:)==0) = 1/sqrt(2);
        one(n1(:)==0 & n2(:)==-1) = -1/sqrt(2);
        if cfg.dimension==1
            seed = one;
        else
            seed = kron(one,one);
        end
        anchors{ni,fi} = struct('N',N,'factor',factor,'seed',seed, ...
            'signature',"odd Bragg product");
        branchSeconds = toc(clockBranch);
        rows(end+1,:) = {cfg.dimension,N,factor,2*N*factor, ...
            0,branchSeconds,branchSeconds}; %#ok<AGROW>
    end
end
preparation = cell2table(rows,'VariableNames', ...
    {'Dimension','N','MassFactor','Q','FineAnchorSeconds','BranchSeconds','Seconds'});
end
