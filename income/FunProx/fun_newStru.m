function [new_P2, index_mtx] = fun_newStru(coef_P2, Tree)
%redefine the index matrix and penalty by minumum spanning tree
new_P2 = 0 * coef_P2;
index_mtx = table2array(Tree.Edges(:,1));
num_edge = size(index_mtx, 1);
for edge = 1:num_edge
    locations = index_mtx(edge, :);
    new_P2(locations(1), locations(2)) = coef_P2(locations(1), locations(2));
end
end

