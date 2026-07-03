function [TildeB, iniB] = fun_inforB(G_cell)
%information of B
K = size(G_cell, 2);

%norm of B
TildeB = zeros(1, K);
%initial value of B
iniB = zeros(size(G_cell{1}, 1), K);
for mac = 1:K
    b = mean(G_cell{mac},2);
    iniB(:, mac) = b;
    TildeB(mac) = norm(b);
end
end