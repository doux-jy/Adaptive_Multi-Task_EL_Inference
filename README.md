# Adaptive Multi-Task Empirical Likelihood Inference (AMELLR)

This repository contains the MATLAB implementation and numerical experiments for the paper **"Adaptive Multi-Task Empirical Likelihood Inference"**.

The proposed AMELLR method constructs adaptive confidence intervals/regions and performs hypothesis testing for multi-task inference problems using empirical likelihood. It automatically identifies tasks that share the same true parameter (vector) and fuses their information, while ignoring tasks with different parameters.

---

## Repository Structure

```text
Adaptive_Multi-Task_EL_Inference/
├── AMEL/                          % Simulation studies
│   ├── sim1_1.m ~ sim1_3.m        % Simulation 1: 1D mean power curves
│   ├── sim2_1.m ~ sim2_3.m        % Simulation 2: 2D linear regression confidence regions
│   ├── sim3_1.m ~ sim3_3.m        % Simulation 3: 4D logistic regression coverage probabilities
│   ├── main_prox.m                % Single-run demo of the AMELLR algorithm
│   ├── def_parameter.m            % Default parameters for main_prox.m
│   ├── FunProx/                   % Core AMELLR algorithm functions
│   ├── FunLinear/                 % Linear regression simulation utilities
│   ├── FunLogistic/               % Logistic regression simulation utilities
│   ├── Para/                      % Parameter files for each simulation scenario
│   └── Result/                    % Generated .mat and .fig results
├── income/                        % Real data analysis
│   ├── main_income_covergraph.m   % Census income confidence region computation
│   ├── try_income.m               % Quick single-point test
│   ├── FunIncome/                 % Income data preparation and utilities
│   └── FunProx/                   % Core AMELLR algorithm functions
├── Result/                        % Final paper figures (PDF/EPS)
└── README.md                      % This file
```

---

## Requirements

- MATLAB (R2018b or later recommended)
- MATLAB Parallel Computing Toolbox (used by `parfor` loops in simulation scripts)

No external MATLAB toolboxes or third-party packages are required beyond the standard library and Parallel Computing Toolbox.

---

## How to Run

Open MATLAB, navigate to the relevant subdirectory, and execute the top-level script for the experiment you want to reproduce.

### Simulation 1: 1D Normal Mean Power Curves

```matlab
cd AMEL
sim1_1   % Case 1: all 9 tasks have different means
sim1_2   % Case 2: three clusters of means
sim1_3   % Case 3: all tasks share the same mean
```

Each script evaluates the AMELLR statistic on a 1-D grid of candidate means, repeats the experiment 1000 times using `parfor`, and plots the rejection probability (power) curve.

### Simulation 2: 2D Linear Regression Confidence Regions

```matlab
cd AMEL
sim2_1   % Case 1: all 9 tasks have different beta vectors
sim2_2   % Case 2: clustered beta vectors
sim2_3   % Case 3: all tasks share the same beta vector
```

Each script builds a 2-D grid over the parameter space, evaluates the AMELLR statistic at each grid point, and draws the 95% confidence region as a scatter plot of accepted points.

### Simulation 3: 4D Logistic Regression Coverage Probabilities

```matlab
cd AMEL
sim3_1   % Case 1: all 9 tasks have different beta vectors
sim3_2   % Case 2: clustered beta vectors
sim3_3   % Case 3: all tasks share the same beta vector
```

Each script tests the AMELLR statistic at the true parameter vectors over 1000 replications and reports the empirical coverage probabilities for both AMELLR and the EL-oracle method.

### Single-Run Demo

```matlab
cd AMEL
main_prox
```

This runs the AMELLR algorithm once for a fixed parameter and compares the computed statistic with the oracle value. It is useful for understanding the algorithm flow and debugging.

### Real Data Analysis: Census Income

```matlab
cd income
try_income               % Quick single-point test
main_income_covergraph   % Full 3-D confidence region grid search (slower)
```

The income analysis uses the UCI Adult (Census Income) dataset, which is already included in `income/FunIncome/`.

- The dataset is partitioned into 6 groups by gender and education level.
- Each group retains 3000 randomly selected samples.
- A logistic regression model is fitted with standardized `age`, `hours-per-week`, and an intercept.

---

## Core Algorithm Functions

The AMELLR algorithm is implemented in the following core functions under `AMEL/FunProx/` and `income/FunProx/`:

| Function | Description |
|----------|-------------|
| `fun_amel.m` | Main proximal gradient iteration alternating between `B` and `Delta` (hence `Lambda`) |
| `fun_inforB.m` | Initialize the `B` matrix from sample estimating equations |
| `fun_coefPenalty.m` | Compute penalty coefficients `v_i` for `P1(B)` and `u_{i,i'}` for `P2(Lambda)` |
| `fun_tree.m` | Build the minimum spanning tree used to reduce fused-penalty complexity |
| `fun_newStru.m` | Reorganize penalty structure based on the MST |
| `fun_linearTrans.m` | Construct the linear transformation matrix `A` and its inverse |
| `fun_coefTrans.m` | Transform penalty coefficients to the surrogate `Delta` space |
| `fun_ell.m` | Compute the final AMELLR statistic from `Lambda`, data, and `B` |
| `fun_oracle.m` | Compute the oracle empirical likelihood statistic for comparison |
| `fun_prox.m` | Proximal operator (soft-thresholding for group lasso) |

---

## Notes

- The code uses a surrogate log function (`fun_log.m` / `fun_diff_log.m`) to stabilize empirical likelihood computation, replacing `log(x)` with a smooth extension when `x` is small. This follows the standard treatment in empirical likelihood literature and does not affect asymptotic theory.
- Step sizes decay as `iter^(-shrink)`, where `shrink` is controlled by `para.lamshrink` and `para.bshrink`.
- Convergence is determined by the Frobenius-norm differences of `B` and `Delta` between iterations, with threshold `1e-4` in the final version.

---

## Data

- **Simulations**: all synthetic data are generated on the fly inside the scripts.
- **Real data**: the UCI Adult dataset is provided in `income/FunIncome/adult.data.csv` and `adult.test.csv`. The original source is available at https://archive.ics.uci.edu/dataset/20/census+income.

---

## Contact

For questions about the method or the code, please refer to the contact information in the paper.
