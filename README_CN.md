# 自适应多任务经验似然推断（AMELLR）

本仓库包含论文 **"Adaptive Multi-Task Empirical Likelihood Inference"** 的 MATLAB 实现与数值实验代码。

AMELLR 方法基于经验似然，用于多任务推断问题中的置信区间/区域估计与假设检验。它能够自动识别具有相同真实参数（向量）的任务，并融合这些任务的信息，同时忽略参数不同的任务。

---

## 目录结构

```text
Adaptive_Multi-Task_EL_Inference/
├── AMEL/                          % 数值模拟研究
│   ├── sim1_1.m ~ sim1_3.m        % 模拟 1：一维均值功效曲线
│   ├── sim2_1.m ~ sim2_3.m        % 模拟 2：二维线性回归置信区域
│   ├── sim3_1.m ~ sim3_3.m        % 模拟 3：四维逻辑回归覆盖率
│   ├── main_prox.m                % AMELLR 算法单次运行示例
│   ├── def_parameter.m            % main_prox.m 的默认参数
│   ├── FunProx/                   % AMELLR 核心算法函数
│   ├── FunLinear/                 % 线性回归模拟相关函数
│   ├── FunLogistic/               % 逻辑回归模拟相关函数
│   ├── Para/                      % 各模拟情形的参数文件
│   └── Result/                    % 生成的 .mat 和 .fig 结果
├── income/                        % 真实数据分析
│   ├── main_income_covergraph.m   % 人口普查收入数据置信区域计算
│   ├── try_income.m               % 快速单点测试
│   ├── FunIncome/                 % 收入数据预处理与工具函数
│   └── FunProx/                   % AMELLR 核心算法函数
├── Result/                        % 论文最终插图（PDF/EPS）
└── README.md                      % 本文件
```

---

## 运行环境

- MATLAB（建议 R2018b 或更高版本）
- MATLAB Parallel Computing Toolbox（模拟脚本中使用了 `parfor`）

除标准库和 Parallel Computing Toolbox 外，不需要其他第三方工具包。

---

## 运行方式

打开 MATLAB，进入对应子目录，直接执行想要复现的实验顶层脚本即可。

### 模拟 1：一维正态均值功效曲线

```matlab
cd AMEL
sim1_1   % 情形 1：9 个任务均值各不相同
sim1_2   % 情形 2：均值呈三簇结构
sim1_3   % 情形 3：所有任务均值相同
```

每个脚本在一维候选均值网格上计算 AMELLR 统计量，通过 `parfor` 重复 1000 次实验，并绘制拒绝概率（功效）曲线。

### 模拟 2：二维线性回归置信区域

```matlab
cd AMEL
sim2_1   % 情形 1：9 个任务参数向量各不相同
sim2_2   % 情形 2：参数向量呈簇结构
sim2_3   % 情形 3：所有任务参数向量相同
```

每个脚本在参数空间构建二维网格，在每个格点处计算 AMELLR 统计量，并将低于置信水平的接受点绘制成散点图，形成 95% 置信区域。

### 模拟 3：四维逻辑回归覆盖率

```matlab
cd AMEL
sim3_1   % 情形 1：9 个任务参数向量各不相同
sim3_2   % 情形 2：参数向量呈簇结构
sim3_3   % 情形 3：所有任务参数向量相同
```

每个脚本在真实参数向量处重复 1000 次实验，输出 AMELLR 方法与 EL-oracle 方法的实证覆盖率。

### 单次运行示例

```matlab
cd AMEL
main_prox
```

该脚本对固定参数单次运行 AMELLR 算法，并将计算结果与 oracle 值进行对比，适合理解算法流程和调试。

### 真实数据分析：人口普查收入

```matlab
cd income
try_income               % 快速单点测试
main_income_covergraph   % 完整三维置信区域格点搜索（较慢）
```

收入分析使用 UCI Adult（Census Income）数据集，数据已包含在 `income/FunIncome/` 中。

- 按性别和教育程度将原始数据划分为 6 个组；
- 每组随机保留 3000 个样本；
- 对标准化后的 `age`、`hours-per-week` 及截距项建立逻辑回归模型。

---

## 核心算法函数

AMELLR 算法的核心函数位于 `AMEL/FunProx/` 和 `income/FunProx/`：

| 函数 | 说明 |
|------|------|
| `fun_amel.m` | 主近端梯度迭代，交替更新 `B` 和 `Delta`（从而得到 `Lambda`） |
| `fun_inforB.m` | 根据样本估计方程初始化 `B` 矩阵 |
| `fun_coefPenalty.m` | 计算惩罚项系数 `v_i`（对应 `P1(B)`）和 `u_{i,i'}`（对应 `P2(Lambda)`） |
| `fun_tree.m` | 构建最小生成树，降低融合惩罚的复杂度 |
| `fun_newStru.m` | 基于最小生成树重新组织惩罚结构 |
| `fun_linearTrans.m` | 构造线性变换矩阵 `A` 及其逆矩阵 |
| `fun_coefTrans.m` | 将惩罚系数变换到 surrogate `Delta` 空间 |
| `fun_ell.m` | 根据 `Lambda`、数据和 `B` 计算最终 AMELLR 统计量 |
| `fun_oracle.m` | 计算 oracle 经验似然统计量用于对比 |
| `fun_prox.m` | 近端算子（组套索软阈值） |

---

## 说明

- 代码使用 surrogate log 函数（`fun_log.m` / `fun_diff_log.m`）来稳定经验似然计算：当 `x` 较小时用光滑延拓替代 `log(x)`。这与经验似然文献中的标准处理一致，不影响渐近理论。
- 步长按 `iter^(-shrink)` 衰减，其中 `shrink` 由 `para.lamshrink` 和 `para.bshrink` 控制。
- 收敛依据相邻两次迭代中 `B` 和 `Delta` 的 Frobenius 范数差判定，最终版本阈值设为 `1e-4`。

---

## 数据

- **模拟实验**：所有合成数据均由脚本在运行时即时生成。
- **真实数据**：UCI Adult 数据集已提供于 `income/FunIncome/adult.data.csv` 和 `adult.test.csv`，原始来源见 https://archive.ics.uci.edu/dataset/20/census+income。

---

## 联系方式

如有关于方法或代码的问题，请参阅论文中的联系方式。
