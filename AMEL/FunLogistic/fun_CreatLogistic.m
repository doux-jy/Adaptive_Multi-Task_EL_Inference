function Data_cell = fun_CreatLogistic(para, seed)
%creat data matrix for K times and store them in cell
K = para.K;

%fix data generation mechanism by seed
%rng(para.seed)
rng(seed)

sigma = eye(para.d) * 0.5 + 0.5 * ones(para.d, para.d);

%generate data
Data_cell = cell(1, K);
for mac = 1:para.K
    X = mvnrnd(zeros(para.d, 1), sigma, para.n)';
    Temp = exp(para.beta(:,mac)' * X);
    Prob = Temp ./ (1 + Temp);
    Y = binornd(1, Prob); 
    Data_cell{mac} = [Y;X];
end
end