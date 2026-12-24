function [components, sizes] = find_components(mask, adjacency)
% Spatial components of retained interbrain connections.
% Adjacent edges share one electrode while the other two electrodes are
% adjacent according to the scalp Delaunay graph. This rule is reconstructed
% because the original component-finding code was not supplied.
[child,adult] = find(mask);
n = numel(child);
components = cell(0,1); sizes = zeros(0,1);
if n==0, return; end
A = ((child==child') & adjacency(adult,adult)) | ...
    (adjacency(child,child) & (adult==adult'));
A(1:n+1:end) = false;
labels = conncomp(graph(A));
for i=1:max(labels)
    index=labels==i;
    components{i,1}=[child(index),adult(index)];
    sizes(i,1)=sum(index);
end
[sizes,idx]=sort(sizes,'descend');
components=components(idx);
end
