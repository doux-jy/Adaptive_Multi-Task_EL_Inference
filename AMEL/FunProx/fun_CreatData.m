function Data_cell = fun_CreatData(para, seed)
%creat data matrix for K times and store them in cell
K = para.K;

%fix data generation mechanism by seed
%rng(para.seed)
rng(seed)

%generate data
Data_cell = cell(1, K);
for mac = 1:para.K
    Data_cell{mac} = mvnrnd(para.mu(:,mac), para.sigma, para.n)';
end
end