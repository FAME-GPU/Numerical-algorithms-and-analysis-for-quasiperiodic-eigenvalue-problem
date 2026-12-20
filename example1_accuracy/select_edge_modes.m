function modes = select_edge_modes(out,gapCenter,target,axis,anchors,keepSides)
% First identify the Bragg pair, then track by mass-weighted overlap.
V = out.vectors;
lambda = out.lambda;
[n1,n2] = ndgrid(out.n,out.n);
pair = (n1==0 & n2==0);
if axis==1
    pair = pair | (n1==-1 & n2==0);
else
    pair = pair | (n1==0 & n2==-1);
end
range = lambda>0.4*target & lambda<1.8*target;
scores = -inf(2,numel(lambda));
for side = 1:2
    candidates = range;
    if keepSides
        candidates = candidates & ((side==1 & lambda<gapCenter) ...
            | (side==2 & lambda>gapCenter));
    end
    if isempty(anchors)
        score = sum(abs(V(pair(:),:)).^2,1);
    else
        c = restrict_mode(anchors(side),out.n);
        norms = real(sum(conj(V).*(out.M*V),1));
        score = abs(c'*out.M*V).^2./(real(c'*out.M*c)*norms);
    end
    scores(side,candidates) = score(candidates);
end

joint = scores(1,:)'+scores(2,:);
joint(1:size(joint,1)+1:end) = -Inf;
[best,index] = max(joint(:));
if ~isfinite(best)
    error('No distinct Bragg branches found in the prescribed spectral window.');
end
[first,second] = ind2sub(size(joint),index);
ids = [first,second];
for side = 1:2
    id = ids(side);
    modes(side) = struct('N',out.N,'n',out.n,'k',out.k, ...
        'c',V(:,id),'lambda',lambda(id), ...
        'algebraicResidual',out.residual(id), ...
        'braggWeight',sum(abs(V(pair(:),id)).^2), ...
        'trackingScore',scores(side,id)); %#ok<AGROW>
end
end

function c = restrict_mode(mode,n)
C = reshape(mode.c,numel(mode.n),numel(mode.n));
[~,pos] = ismember(n,mode.n);
c = reshape(C(pos,pos),[],1);
end
