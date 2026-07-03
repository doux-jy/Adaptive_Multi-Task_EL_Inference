%add path
currentPath = pwd;
addpath([currentPath, '\FunProx']);
addpath([currentPath, '\FunLinear']);
addpath([currentPath, '\Para']);

%parameter for calculation
para2_1

%creat data and calculate g(X,theta)
Data_cell = fun_CreatLinear(para, para.seed);

row = [0.5:0.02:1.5, 2.5:0.02:3.5, 4.5:0.02:5.5];
col = [0.5:0.02:1.5, 2.5:0.02:3.5, 4.5:0.02:5.5];
numRows = length(row) * length(col);
test_theta = zeros(2, numRows);
index = 1;
for i = 1:length(row)
    for j = 1:length(col)
        test_theta(1, index) = row(i);
        test_theta(2, index) = col(j);
        index = index + 1;
    end
end

num_test = size(test_theta, 2);

result_ell = zeros(1, num_test);

parfor i = 1:num_test
    test_beta = test_theta(:, i);
    
    G_cell = fun_gLinear(Data_cell, para, test_beta);
    
    %initial information of B (defined by tilde_B)
    [TildeB, iniB] = fun_inforB(G_cell);
    
    %coefficient of the penalty term
    [coef_P1, coef_P2] = fun_coefPenalty(TildeB, para);
    
    %simplify the penalty structure of the fused term (by a minimum spanning
    %tree) and update the penalty structure
    Tree = fun_tree(iniB);
    [coef_P2, index_mtx] = fun_newStru(coef_P2, Tree);
    
    %transformation matrix and its inverse matrix
    [A, Ainv] = fun_linearTrans(index_mtx, para);
    
    %coefficients before delta
    coef_Ptrans = fun_coefTrans(index_mtx, coef_P2);
    
    %proximal gradient update alternately and record the time
    [Lam, B] = fun_amel(coef_Ptrans, coef_P1, Ainv, G_cell, iniB, para);
    
    %empirical likelihood statistic with given Lam and B
    ell_mtx = fun_ell(Lam, G_cell, B);
    ell = sum(ell_mtx);
    
    result_ell(1, i) = ell;
end

threshold = chi2inv(0.95, 2);
result = (result_ell < threshold) .* (result_ell > -0.1);

selectedColumns = test_theta(:, result == 1);

x = selectedColumns(1, :);
y = selectedColumns(2, :);

% Draw scatter plot
scatter(x, y);