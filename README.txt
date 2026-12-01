# SARNA

> 
> 基于 FCN 配对概率矩阵与模拟退火的 RNA 二级结构预测 | RNA secondary structure prediction using FCN pairing matrix and simulated annealing

## 简介 / Overview

SARNA 是一个 MATLAB 实现的 RNA 二级结构预测算法。该方法利用预训练全卷积网络（FCN）输出碱基配对概率矩阵，提取候选茎区后，采用模拟退火在相容茎区空间中搜索最小自由能结构。对比 RNAfold、CentroidHomfold、REDfold、E2Efold、CNNfold，本算法在 F1、SP、SS、ACC 指标上取得更优性能。

SARNA is a MATLAB implementation for RNA secondary structure prediction. It leverages a pre-trained fully convolutional network (FCN) to generate base-pairing probability matrices. Candidate stems are extracted, and simulated annealing is used to search the minimum-free-energy structure among compatible stems. Compared with RNAfold, CentroidHomfold, REDfold, E2Efold and CNNfold, SARNA achieves better F1, SP, SS and ACC scores.

## 环境依赖 / Requirements

- MATLAB ≥ R2016a 
- 权重文件：`trained_model_U_A12.mat`（放置于代码目录）
- 输入：仅大写 A/C/G/U RNA 序列
- 可选：`convert_pth_to_mat.py`，用于 PyTorch pth 权重转 mat
- MATLAB ≥ R2016a 
- Weight file: `trained_model_U_A12.mat` (put in the same folder)
- Input: RNA sequence with uppercase A/C/G/U only
- Optional: `convert_pth_to_mat.py` to convert PyTorch .pth checkpoint to .mat

## 文件说明 / File List

- `xcz4Demo.m`：主入口，完整预测流水线
- `test1.m`：FCN 推理，输出配对概率矩阵
- `StructureTrans.m`：最近邻模型自由能计算
- 其余函数：编码、卷积、茎区提取、相容性判断、茎区合并等工具函数
- `xcz4Demo.m`: Main entry, full prediction pipeline
- `test1.m`: FCN inference for pairing probability matrix
- `StructureTrans.m`: Nearest-neighbor free energy calculator
- Other functions: encoder, convolution, stem extraction, compatibility check, stem merging, etc.

## 使用方法 / Usage

### 单序列预测 / Single sequence

修改 `xcz4Demo.m` 中的序列`s`，MATLAB 命令行执行：

```
[rank1,s,merge,E] = xcz4Demo(s);
```

输出：

- `merge`：dot-bracket 二级结构
- `E`：最优结构自由能
- `rank1`：排序后的候选茎区集合

Set RNA sequence `s` inside `xcz4Demo.m`, run in MATLAB:

```
[rank1,s,merge,E] = xcz4Demo(s);
```

Outputs:

- `merge`: dot-bracket secondary structure
- `E`: free energy of optimal structure
- `rank1`: sorted candidate stems

### 批量测试 / Batch inference

取消注释 CSV 读取与写入代码，读取`RNAStructure_Test.csv`，结果自动保存至`test.csv`，用于 ACC、SS、SP、F1 评估。

Uncomment CSV I/O block. Reads `RNAStructure_Test.csv` and writes predictions to `test.csv` for ACC, SS, SP, F1 evaluation.

### 模拟退火参数 / SA hyperparameters

```
T=100*n_seq; %初始温度 Initial temperature
L=40;        %每温度迭代步数 Steps per temperature
K=0.6;       %降温系数 Cooling rate
```



## 算法流程 / Pipeline

FCN 配对矩阵 → 二值化 + 碱基合法性过滤 → 茎区提取与约束校正 → 茎区相容性合并 → 模拟退火寻优 → 输出最优 dot-bracket 与自由能

FCN pairing matrix → binarization + valid pair filtering → stem extraction & constraint correction → compatible stem merging → simulated annealing optimization → output optimal dot-bracket and free energy

## 注意事项 / Notes

1. 仅支持 A/C/G/U，输入建议大写；
2. 缺失`trained_model_U_A12.mat`会报错；
3. 自由能为自研查表实现，不等同 RNAfold 热力学内核；
4. 代码内置绘图代码，取消注释可查看自由能收敛曲线。
1. Only A/C/G/U are accepted; uppercase is preferred.
2. Missing `trained_model_U_A12.mat` causes runtime error.
3. Free energy uses custom lookup tables, not identical to RNAfold thermodynamic engine.
4. Energy curve plotting is commented out; uncomment for convergence visualization.

## 引用 / Citation

如使用本代码，请引用我们的论文。
Please cite our paper if you use this repository