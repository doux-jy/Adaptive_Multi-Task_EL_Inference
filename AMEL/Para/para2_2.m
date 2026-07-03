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
para.seed = 2568; % random seed for data generation
para.d = 2; % data dimension
rng(para.seed)
para.beta = [1,1; 1,5; 1,5; 1,5; 3,3; 3,3; 3,3; 3,3; 3,3]'; % true parameters

% Test parameters
%para.theta = para.mu(:,1);

% Proximal algorithm parameters
%para.isAcc = false; % whether to use accelerated algorithm (finally decided not to use)
para.inistep_b = 0.00001; % initial step size
para.inistep_lam = 0.00001;
para.maxiter = 1000; % maximum number of iterations
para.lamshrink = 0.5; % shrinkage coefficient for lambda update iter^(-lamshrink)
para.bshrink = 0.5; % shrinkage coefficient for b update iter^(-bshrink)
para.addline = 0.5; % coefficient added to the last row of the linear transformation matrix



