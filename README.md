# Supernodal Workload Generator (PDF Method)

本项目用于从稀疏对称正定（SPD）矩阵生成“超节点（supernodal）Cholesky 分解”工作负载描述，输出为 JSON，包含任务（tasks）与张量（tensors）的逻辑图，便于后续仿真或性能建模。

## 目录结构与文件作用

- main.py
  - 命令行入口，负责参数解析、调用矩阵获取/分析、构建工作负载并写出 JSON。
- matrix_provider.py
  - 获取矩阵数据：优先使用本地 .mtx；若未指定则从 SuiteSparse 获取 SPD 矩阵。
- matrix_analyzer.py
  - 进行矩阵结构分析与超节点构建：读取矩阵、重排、估计消去树、构建/松弛超节点、估计每个超节点的 nu。
- workload_builder.py
  - 根据分析结果生成“符号阶段 + 数值阶段”的任务列表和张量列表，并估计各算子的计算量（FLOPs）。
- json_writer.py
  - 将 workload 字典写出为 JSON 文件。

## 运行方式

```bash
python main.py --matrix <SuiteSparse矩阵名>
# 或者
python main.py --local-mtx path/to/local.mtx
```

常用参数：
- --ordering: amd|metis|natural|nesdis（若启用 CHOLMOD）
- --max-supernode-size: 超节点最大宽度
- --overlap-threshold: 列模式重叠阈值
- --max-fill-ratio: 超节点松弛时允许的填充率
- --dtype: fp32|fp64|int32|int64
- --out: 输出 JSON 路径

## 整体流程（从输入到输出）

1. 获取矩阵（matrix_provider.py）
   - 若传入 --local-mtx：直接使用本地文件。
   - 否则通过 ssgetpy 从 SuiteSparse 搜索 SPD 矩阵并下载。

2. 结构分析（matrix_analyzer.py）
   - 读取 .mtx 并转换为 CSC 稀疏矩阵。
   - 取上三角并构造对称矩阵（保证 SPD 结构一致）。
   - 若可用 CHOLMOD：使用其内部重排并返回符号信息；否则退化为 RCM 重排 + 下三角近似。
   - 基于重排后的矩阵估计消去树（elimination tree）。
   - 构建基础超节点，再在填充率约束下进行松弛合并。
   - 构建超节点树（父子关系），估计每个超节点的 nu（面板高度）。

3. 构建工作负载（workload_builder.py）
   - 创建输入张量（A、b）与输出张量（x）。
   - 构建符号分析阶段任务（ordering、etree、postorder、colcount、supernode_partition、relax、symbolic_pattern）。
   - 构建数值分解阶段任务（面板更新、装配、POTRF、TRSM）。
   - 添加前向/后向三角求解任务。

4. 输出 JSON（json_writer.py）
   - 将 tensors 与 tasks 写入 JSON 文件。

## 各文件实现细节

### 1) main.py

- 解析命令行参数。
- 调用 matrix_provider 获取矩阵路径。
- 调用 matrix_analyzer 生成矩阵元信息 MatrixMeta。
- 调用 build_supernodal_workload 生成 workload。
- 调用 write_workload 写出 JSON。
- 打印摘要信息（规模、nnz、超节点数量、重排方法来源）。

### 2) matrix_provider.py

- fetch_suitesparse_spd:
  - 通过 ssgetpy.search 找 SPD 矩阵。
  - 下载并解压 .mtx 文件。
- matrix_provider:
  - 若指定本地文件，直接返回。
  - 否则调用 fetch_suitesparse_spd 返回下载结果。

### 3) matrix_analyzer.py

- load_csc_spd:
  - mmread 读取矩阵。
  - 转为 CSC；要求方阵。
  - 用上三角构造对称矩阵，避免对角重复。
- factor_pattern_with_fallback:
  - 有 CHOLMOD 时：使用其重排与 L 的结构。
  - 无 CHOLMOD 时：使用 RCM 重排 + tril 作为结构近似。
- estimate_etree_from_upper:
  - 依据上三角非零模式估计消去树 parent。
- build_basic_supernodes:
  - 在消去树允许的前提下，根据列模式重叠度合并相邻列。
  - 超过最大宽度则停止合并。
- relax_supernodes:
  - 进一步合并相邻超节点，并估计合并后的填充率。
  - 若填充率超阈值或宽度超限则停止。
- build_supernode_tree:
  - 将列级消去树映射到超节点级父子关系。
- estimate_sn_nu:
  - 统计每个超节点的后沿行集合大小（以启发式方式估计）。

### 4) workload_builder.py

- 定义 DTYPE_BYTES：不同数据类型的字节数。
- build_supernodal_workload：
  - 添加输入张量 A、b。
  - 添加符号分析阶段任务（见下文算子说明）。
  - 遍历每个超节点：生成更新、装配、POTRF、TRSM 任务。
  - 添加前向/后向三角求解任务。

### 5) json_writer.py

- write_workload:
  - 将 workload 字典写为 JSON。

## 数学建模与任务映射（全流程）

以下给出完整的数学表达、每个 task 的输入输出格式、计算公式与 FLOPs 估算（与实现一致，均为建模级估算）。

### 符号与张量格式

- $A \in \mathbb{R}^{n\times n}$：重排前 SPD 稀疏矩阵，非零数 $nnz$。
- $P$：置换矩阵，$A_p=PAP^T$，perm 为其索引向量。
- $L$：Cholesky 因子，$A_p=LL^T$。
- 超节点 $S_k$：一组连续列，宽度 $n_s=|S_k|$。
- 后沿 $U_k$：超节点 $S_k$ 的前沿行集合，大小 $n_u=|U_k|$。
- 子节点贡献数 $N_{contrib}$：对子更新块数量。
- 元素字节数 $w$：由 dtype 决定（fp32=4, fp64=8, int32=4, int64=8）。

主要张量大小（与实现一致）：
- `A`：size_bytes=$\max(1,nnz)\cdot(w+4)$，shape=$[n,n]$，num_elements=$nnz$。
- `b`, `y`, `x`：size_bytes=$n\cdot w$，shape=$[n]$。
- `perm`, `elim_tree`, `postorder`, `colcounts`：size_bytes=$n\cdot4$，dtype=int32，shape=$[n]$。
- `supernodes`, `relaxed_supernodes`：size_bytes=$\max(1,N_{sn})\cdot8$，dtype=int64，shape=$[N_{sn}]$。
- `lnz_pattern`：size_bytes=$\max(1,nnz)\cdot4$，dtype=int32，shape=$[nnz]$。
- `frontal_k`：size_bytes=$\max(1,(n_s+n_u)^2)\cdot w$，shape=$[n_s+n_u,n_s+n_u]$。
- `l11_k`：size_bytes=$\max(1,n_s^2)\cdot w$，shape=$[n_s,n_s]$。
- `panel_k`：size_bytes=$\max(1,n_u\cdot n_s)\cdot w$，shape=$[n_u,n_s]$。
- `contrib_c_to_k`：size_bytes=$\max(1,n_s^2)\cdot w$，shape=$[n_s,n_s]$。

### 符号分析阶段（tasks 1-7）

1) sn_ordering（ordering）
   - 输入：A
   - 输出：perm
   - 计算公式（目标）：
     $$P=\arg\min_P \; nnz\big(\mathrm{chol}(PAP^T)\big)$$
   - 运算量估算：$\approx 0.2\cdot nnz$。

2) sn_etree（symbolic_etree）
   - 输入：A, perm
   - 输出：elim_tree
   - 计算公式（消去树定义）：
     $$parent(j)=\min\{i>j\;|\;L_{ij}\neq 0\}\;\text{或}\;-1\;\text{(根)}$$
   - 运算量估算：$\approx nnz$。

3) sn_postorder（postorder）
   - 输入：elim_tree
   - 输出：postorder
   - 计算公式：对消去树做后序遍历得到序列 $postorder$。
   - 运算量估算：$\approx n$。

4) sn_colcount（colcount）
   - 输入：A, elim_tree
   - 输出：colcounts
   - 计算公式：
     $$colcount(j)=|\{i\ge j\;|\;L_{ij}\neq 0\}|$$
   - 运算量估算：$\approx nnz$。

5) sn_basic_partition（supernode_partition）
   - 输入：elim_tree, colcounts
   - 输出：supernodes
   - 计算公式（结构相同的相邻列合并）：
     $$S_k=\{j,j+1,\dots\}\;\text{s.t.}\;pattern(j)=pattern(j+1),\;parent(j)=j+1$$
   - 运算量估算：$\approx n$。

6) sn_relax（supernode_relax）
   - 输入：supernodes
   - 输出：relaxed_supernodes
   - 计算公式（按填充率合并）：
     $$\text{merge if } \frac{\text{logical\_zeros}}{\text{dense\_size}}\le \tau$$
   - 运算量估算：$\approx n$。

7) sn_symbolic_pattern（symbolic_pattern）
   - 输入：relaxed_supernodes
   - 输出：lnz_pattern
   - 计算公式：
     $$\text{pattern}(L)=\bigcup_k \text{pattern}(S_k)$$
   - 运算量估算：$\approx nnz$。

### 数值分解阶段（左看超节点 Cholesky，按超节点 k）

设前沿矩阵按 $S_k/U_k$ 分块：
$$
F_k=\begin{bmatrix}
F_{SS} & F_{SU}^T\\
F_{SU} & F_{UU}
\end{bmatrix}
$$

1) sn_update_child_to_parent（syrk_gemm）
  - 输入：`panel_child`
  - 输出：`contrib_child_to_k`
   - 计算公式（对子贡献块）：
     $$C_{SS}=L_{US}^{(child)}\left(L_{US}^{(child)}\right)^T$$
   - 运算量估算：$\approx 2\cdot n_s\cdot n_{u,child}^2$。

2) sn_assemble_k（assemble）
  - 输入：`A`, `contrib_*_to_k`
  - 输出：`frontal_k`
   - 计算公式：
     $$F_k\leftarrow A(S_k\cup U_k, S_k\cup U_k)-\sum C^{(child)}$$
   - 运算量估算：$\approx n_s^2\cdot N_{contrib}$。

3) sn_potrf_k（potrf）
  - 输入：`frontal_k`
  - 输出：`l11_k`
   - 计算公式：
     $$F_{SS}=L_{SS}L_{SS}^T$$
   - 运算量估算：$\approx n_s^3/3$。

4) sn_trsm_k（trsm）
  - 输入：`frontal_k`, `l11_k`
  - 输出：`panel_k`
   - 计算公式：
     $$L_{US}=F_{US}L_{SS}^{-T}$$
   - 运算量估算：$\approx n_u\cdot n_s^2$。

### 求解阶段

1) sn_forward_solve（triangular_solve）
   - 输入：b
   - 输出：y
   - 计算公式：
     $$Ly=b$$
   - 运算量估算：$\approx 2\cdot nnz$。

2) sn_backward_solve（triangular_solve）
   - 输入：y
   - 输出：x
   - 计算公式：
     $$L^T x=y$$
   - 运算量估算：$\approx 2\cdot nnz$。

## 输出 JSON 结构概览

- name: workload 名称
- tensors: 张量列表（包含大小、数据类型、访问模式等）
- tasks: 任务列表（包含算子类型、输入输出、估计 FLOPs 等）

每个 task 中的 compute_flops 字段即上述估计结果。
