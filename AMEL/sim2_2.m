%add path
currentPath = pwd;
addpath([currentPath, '\FunProx']);
addpath([currentPath, '\FunLinear']);
addpath([currentPath, '\Para']);

%parameter for calculation
para2_2

%creat data and calculate g(X,theta)
Data_cell = fun_CreatLinear(para, para.seed);


A1 = 0.7:0.01:1.3;
B1 = 0.7:0.01:1.3;
numRows = length(A1) * length(B1);
C1 = zeros(2, numRows);
index = 1;
for i = 1:length(A1)
    for j = 1:length(B1)
        C1(1, index) = A1(i);
        C1(2, index) = B1(j);
        index = index + 1;
    end
end

A2 = 0.8:0.01:1.2;
B2 = 4.8:0.01:5.2;
numRows = length(A2) * length(B2);
C2 = zeros(2, numRows);
index = 1;
for i = 1:length(A2)
    for j = 1:length(B2)
        C2(1, index) = A2(i);
        C2(2, index) = B2(j);
        index = index + 1;
    end
end

A3 = 2.8:0.01:3.2;
B3 = 2.8:0.01:3.2;
numRows = length(A3) * length(B3);
C3 = zeros(2, numRows);
index = 1;
for i = 1:length(A3)
    for j = 1:length(B3)
        C3(1, index) = A3(i);
        C3(2, index) = B3(j);
        index = index + 1;
    end
end

test_theta = [C1, C2, C3];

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