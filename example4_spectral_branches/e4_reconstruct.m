function geometry = e4_reconstruct(reciprocal,cfg)
% Cache the original direct Fourier sum for all bands and Bloch points.
axisValues = cfg.physical.first+(1:cfg.physical.count)'*cfg.physical.step;
geometry.points = e4_grid(axisValues,cfg.dimension);
geometry.epsilon = cfg.material(geometry.points*cfg.P.');
geometry.reciprocal = reciprocal;
geometry.basis = complex(zeros(size(geometry.points,1),size(reciprocal,1)));
for first=1:128:size(geometry.points,1)
    ids = first:min(first+127,size(geometry.points,1));
    geometry.basis(ids,:) = exp(1i*geometry.points(ids,:)*reciprocal.');
end
end
