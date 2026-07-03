% Set parameters
a1 = 5;
a2 = 10;
para.n = 1000; % sample size
para.K = 9; % number of tasks
para.N = para.n * para.K; % total sample size
para.w = 3; % common gamma coefficient
para.an = a1 * para.n^(5/4); % tuning parameter for the first penalty
para.bn = a2 * para.n^(-1/2); % tuning parameter for the second penalty
para.expand = 2;

% Sample parameters
para.seed = 351; % random seed for data generation
para.d = 2; % data dimension
rng(para.seed)
para.mu = [1,1; 1,5; 1,5; 1,5; 3,3; 3,3; 3,3; 3,3; 3,3]'; % true parameters
para.sigma = eye(para.d)*0.5 + ones(2)*0.5; % covariance matrix

% Proximal algorithm parameters
%para.isAcc = false; % whether to use accelerated algorithm (finally decided not to use)
para.inistep_b = 0.0003; % initial step size
para.inistep_lam = 0.0002;
para.maxiter = 1000; % maximum number of iterations
para.lamshrink = 1; % shrinkage coefficient for lambda update iter^(-lamshrink)
para.bshrink = 1; % shrinkage coefficient for b update iter^(-bshrink)
para.addline = 1; % coefficient added to the last row of the linear transformation matrix
