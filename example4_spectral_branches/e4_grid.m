function points = e4_grid(axisValues,dimension)
% ndgrid ordering, shared by the Fourier and physical grids.
axes = cell(1,dimension);
[axes{:}] = ndgrid(axisValues);
points = zeros(numel(axes{1}),dimension);
for j = 1:dimension
    points(:,j) = axes{j}(:);
end
end
