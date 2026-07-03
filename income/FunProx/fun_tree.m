function Tree = fun_tree(iniB)
%calculate the minimum spanning tree
K = size(iniB, 2);

%distance between nodes (defined by iniB)
dist_mtx = zeros(K, K);
for mac1 = 1:K
    for mac2 = 1:K
        dist_mtx(mac1, mac2) = norm(iniB(:, mac1) - iniB(:, mac2));
    end
end

%minimum spanning tree
G = graph(dist_mtx);
Tree = minspantree(G, 'Method','sparse','Type','forest');
end