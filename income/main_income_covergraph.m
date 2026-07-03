%add path
currentPath = pwd;
addpath([currentPath, '\FunProx']);
addpath([currentPath, '\FunIncome']);

income_creat_data

%parameter for calculation
def_parameter_income


range1 = -1.3:0.01:-0.1;
range2 = -0.1:0.01:0.1;
range3 = -0.1:0.01:0.1;

num1 = size(range1, 2);
num2 = size(range2, 2);
num3 = size(range3, 2);

result_mtx = zeros(num1,num2,num3);

parfor r1 = 1:num1
    for r2 = 1:num2
        for r3 = 1:num3
            test = [range1(r1);range2(r2);range3(r3)];
            
            %define theta
            beta = test;
            
            %creat data and calculate g(X,theta)
            G_cell = fun_gIncome(x, y, para, beta);
            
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
            
            result_mtx(r1,r2,r3) = ell;
        end
    end
end

threshold = chi2inv(0.95,3);
coverpoint_mtx = result_mtx<threshold;

% Get indices of nonzero elements
[row, col, depth] = ind2sub(size(coverpoint_mtx), find(coverpoint_mtx));

% Get corresponding 3D coordinates
x = range1(row);
y = range2(col);
z = range3(depth);

% Draw 3D scatter plot
scatter3(x, y, z, 'filled');
xlabel('beta0');
ylabel('beta1');
zlabel('beta2');
title('3D Scatter Plot');