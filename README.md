# Supernodal Workload Generator 

本项目用于从稀疏对称正定（SPD）矩阵生成“超节点（supernodal）Cholesky 分解”工作负载描述，输出为 JSON，包含任务（tasks）与张量（tensors）的逻辑图，便于后续仿真或性能建模。

## 目录结构与文件作用

- **main.py**
  命令行入口，负责参数解析、调用矩阵获取/分析、构建工作负载并写出 JSON。
- **matrix_provider.py**
  获取矩阵数据：优先使用本地 `.mtx`；若未指定则从 SuiteSparse 获取 SPD 矩阵。
- **matrix_analyzer.py**
  进行矩阵结构分析与超节点构建：读取矩阵、重排、估计消去树、构建/松弛超节点、估计每个超节点的 $n_u$（面板高度）。
- **workload_builder.py**
  根据分析结果生成“符号阶段 + 数值阶段”的任务列表和张量列表，并估计各算子的计算量（FLOPs）。
- **json_writer.py**
  将 workload 字典写出为 JSON 文件。

## 运行方式

```bash
python main.py --matrix <SuiteSparse矩阵名>
# 或者
python main.py --local-mtx path/to/local.mtx
```

**常用参数：**
- `--ordering`: amd|metis|natural|nesdis（若安装了 `scikit-sparse` 启用 CHOLMOD 时可用）
- `--max-supernode-size`: 超节点最大宽度，默认 64
- `--overlap-threshold`: 基础列模式合并的重叠阈值（Jaccard 相似度），默认 0.85
- `--max-fill-ratio`: 超节点松弛合并时允许的逻辑零元素填充率，默认 0.35
- `--dtype`: 张量数据类型 fp32|fp64|int32|int64，默认 fp64
- `--out`: 输出 JSON 路径

---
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

## 核心数学符号说明

在后续定义中，使用以下统一的数学符号体系：
- $n$: 矩阵的维度大小 (`meta.rows`)。
- $nnz$: 矩阵的非零元素数量 (`meta.nnz`)。
- $N_{sn}$: 超节点的总数量。
- $k$: 当前正在处理的超节点索引。
- $child$: 超节点 $k$ 在消去树中的子节点。
- $n_s$: 超节点 $k$ 包含的列数（宽度）。
- $n_u$: 超节点 $k$ 在对角块下方的非零行数（面板/前沿高度，代码中对应 `nu`）。
- $n_{u,c}$: 子节点 $child$ 的面板高度（代码中对应 `child_nu`）。
- $w$: 每个元素的字节数（取决于 `--dtype`，如 fp64 时 $w=8$）。

---

## 核心张量 (Tensors) 映射与定义

以下列出 JSON 中出现的所有张量，包括代码名称、数学符号和形状（Shape）。

- 代码名称: `A`
  数学符号: $A$
  形状: $[n, n]$

- 代码名称: `b`
  数学符号: $b$
  形状: $[n]$

- 代码名称: `perm`
  数学符号: $P$ （置换矩阵/向量）
  形状: $[n]$

- 代码名称: `elim_tree`
  数学符号: $T$ （消去树父节点数组）
  形状: $[n]$

- 代码名称: `postorder`
  数学符号: $post$ （消去树的后序遍历序列）
  形状: $[n]$

- 代码名称: `colcounts`
  数学符号: $c$ （每列非零元素个数）
  形状: $[n]$

- 代码名称: `supernodes`
  数学符号: $S_{basic}$ （初始超节点列集合）
  形状: $[N_{sn}]$

- 代码名称: `relaxed_supernodes`
  数学符号: $S_{relax}$ （合并松弛后的超节点列集合）
  形状: $[N_{sn}]$

- 代码名称: `lnz_pattern`
  数学符号: $\mathcal{P}(L)$ （Cholesky 因子的非零结构）
  形状: $[nnz]$

- 代码名称: `frontal_{k}`
  数学符号: $F_k$ （第 $k$ 个超节点的前沿矩阵）
  形状: $[n_s + n_u, n_s + n_u]$

- 代码名称: `l11_{k}`
  数学符号: $L_{SS}^{(k)}$ （第 $k$ 个超节点对应的对角下三角块）
  形状: $[n_s, n_s]$

- 代码名称: `panel_{k}`
  数学符号: $L_{US}^{(k)}$ （第 $k$ 个超节点对应的非对角矩形块面板）
  形状: $[n_u, n_s]$

- 代码名称: `contrib_{child}_to_{k}`
  数学符号: $C^{(c \to k)}$ （子节点向父节点 $k$ 的更新贡献块）
  形状: $[n_s, n_s]$

- 代码名称: `y`
  数学符号: $y$ （前向代换的中间结果向量）
  形状: $[n]$

- 代码名称: `x`
  数学符号: $x$ （最终求解的未知向量）
  形状: $[n]$

---

## 数学建模与任务映射 (Tasks)

### 1. 符号分析阶段 (Symbolic Analysis)

**1) sn_ordering** (计算减少填充的重排)
- **输入:** `A` ($A$, $[n, n]$) 
- **输出:** `perm` ($P$, $[n]$)
- **数学公式:** $P = \arg\min_P \; nnz\big(\mathrm{chol}(P A P^T)\big)$
  - 含义: 寻找一个置换矩阵 $P$，使得重排后矩阵 $PAP^T$ 的 Cholesky 分解所产生的非零元素数量（fill-ins）尽可能小。
- **运算量:** $\approx 0.2 \cdot nnz$ FLOPs

**2) sn_etree** (构建消去树)
- **输入:** `A` ($A$, $[n, n]$), `perm` ($P$, $[n]$) 
- **输出:** `elim_tree` ($T$, $[n]$)
- **数学公式:** $T[j] = \min \{ i > j \mid L_{ij} \neq 0 \} \text{ (或根节点为-1)}$
  - 含义: 确定每个列 $j$ 在消去树中的父节点 $T[j]$，父节点是因式分解矩阵 $L$ 中列 $j$ 对角线下方的第一个非零元素所在行。
- **运算量:** $\approx nnz$ FLOPs

**3) sn_postorder** (消去树后序遍历)
- **输入:** `elim_tree` ($T$, $[n]$) 
- **输出:** `postorder` ($post$, $[n]$)
- **数学公式:** $post = \text{PostOrderTraversal}(T)$
  - 含义: 对消去树 $T$ 进行后序遍历，生成利于后续并行计算的节点处理拓扑顺序 $post$。
- **运算量:** $\approx n$ FLOPs

**4) sn_colcount** (估计列非零元数量)
- **输入:** `A` ($A$, $[n, n]$), `elim_tree` ($T$, $[n]$) 
- **输出:** `colcounts` ($c$, $[n]$)
- **数学公式:** $c[j] = |\{ i \ge j \mid L_{ij} \neq 0 \}|$
  - 含义: 根据原矩阵结构和消去树，在不进行数值分解的情况下，计算出未来 $L$ 矩阵每一列的非零元素数量 $c[j]$。
- **运算量:** $\approx nnz$ FLOPs

**5) sn_basic_partition** (基础超节点划分)
- **输入:** `elim_tree` ($T$, $[n]$), `colcounts` ($c$, $[n]$) 
- **输出:** `supernodes` ($S_{basic}$, $[N_{sn}]$)
- **数学公式:** $S_k = \{ j, j+1, \dots \} \;\text{s.t.}\; \mathcal{P}(L_{*j}) \setminus \{j\} = \mathcal{P}(L_{*,j+1}) \setminus \{j+1, j\} \text{ 且 } T[j]=j+1$
  - 含义: 将消去树上具有相同非零模式（$\mathcal{P}$）且连续的列合并为一个基础超节点 $S_k$。
- **运算量:** $\approx n$ FLOPs

**6) sn_relax** (超节点松弛合并)
- **输入:** `supernodes` ($S_{basic}$, $[N_{sn}]$) 
- **输出:** `relaxed_supernodes` ($S_{relax}$, $[N_{sn}]$)
- **数学公式:** $\text{Merge } S_i, S_j \text{ if } \frac{\text{logical\_zeros}}{\text{dense\_size}} \le \tau$
  - 含义: 强制合并相邻超节点，如果因为合并导致的稀疏块变稠密引入的“逻辑零元素”比例小于阈值 $\tau$（`max_fill_ratio`），以此提升后续稠密矩阵运算的效率。
- **运算量:** $\approx n$ FLOPs

**7) sn_symbolic_pattern** (构建符号非零模式)
- **输入:** `relaxed_supernodes` ($S_{relax}$, $[N_{sn}]$)
- **输出:** `lnz_pattern` ($\mathcal{P}(L)$, $[nnz]$)
- **数学公式:** $\mathcal{P}(L) = \bigcup_k \mathcal{P}(S_k)$
  - 含义: 将每个松弛超节点的稠密块结构映射回全局，得到完整的 $L$ 矩阵符号非零模式。
- **运算量:** $\approx nnz$ FLOPs

---

### 2. 数值分解阶段 (Left-looking Numeric Factorization)

对于每个超节点 $k$ （包含 $n_s$ 列，面板高度为 $n_u$），依次执行以下任务：

**1) sn_update_child_to_k** (计算子节点对当前节点的更新贡献)
*(注: 对超节点 $k$ 的每个子节点均存在此任务)*
- **输入:** `panel_{child}` ($L_{US}^{(c)}$, $[n_{u,c}, n_{s,c}]$) 
- **输出:** `contrib_{child}_to_{k}` ($C^{(c \to k)}$, $[n_s, n_s]$)
- **数学公式:** $C^{(c \to k)} = L_{US}^{(c)} \big(L_{US}^{(c)}\big)^T \big|_{S_k \times S_k}$
  - 含义: 使用子节点的面板矩阵 $L_{US}^{(c)}$ 计算外积。该乘积中映射到父超节点 $k$ 对角线区域的块，即为对父节点更新的贡献矩阵 $C^{(c \to k)}$。
- **运算量:** $\approx 2 \cdot n_s \cdot n_{u,c}^2$ FLOPs

**2) sn_assemble_k** (装配前沿矩阵)
- **输入:** `A` ($A$, $[n, n]$), `{多个}contrib_{child}_to_{k}` ($C^{(c \to k)}$, $[n_s, n_s]$) 
- **输出:** `frontal_{k}` ($F_k$, $[n_s+n_u, n_s+n_u]$)
- **数学公式:** $F_k \leftarrow A(S_k \cup U_k, S_k \cup U_k) - \sum_{c \in child} C^{(c \to k)}$
  - 含义: 从原始矩阵 $A$ 中提取当前超节点对应的稠密块区域，并减去所有子节点传递上来的贡献 $C^{(c \to k)}$，组装成当前节点的前沿矩阵 $F_k$。
- **运算量:** $\approx n_s^2 \cdot \max(1, N_{contrib})$ FLOPs（$N_{contrib}$ 为子节点个数）

**3) sn_potrf_k** (前沿矩阵对角块 Cholesky 分解)
- **输入:** `frontal_{k}` ($F_k$, $[n_s+n_u, n_s+n_u]$) 
- **输出:** `l11_{k}` ($L_{SS}^{(k)}$, $[n_s, n_s]$)
- **数学公式:** $F_{SS} = L_{SS}^{(k)} \big(L_{SS}^{(k)}\big)^T$
  - 含义: 取前沿矩阵 $F_k$ 左上角的 $n_s \times n_s$ 块 $F_{SS}$，对其进行标准的稠密 Cholesky 分解，求得下三角因子 $L_{SS}^{(k)}$。
- **运算量:** $\approx n_s^3 / 3$ FLOPs

**4) sn_trsm_k** (面板更新与三角矩阵求解)
- **输入:** `frontal_{k}` ($F_k$, $[n_s+n_u, n_s+n_u]$), `l11_{k}` ($L_{SS}^{(k)}$, $[n_s, n_s]$) 
- **输出:** `panel_{k}` ($L_{US}^{(k)}$, $[n_u, n_s]$)
- **数学公式:** $L_{US}^{(k)} = F_{SU} \big(L_{SS}^{(k)}\big)^{-T}$
  - 含义: 取前沿矩阵非对角块 $F_{SU}$（大小为 $n_u \times n_s$），通过解右侧包含因子 $L_{SS}^{(k)}$ 的三角形方程组（TRSM 操作），计算出当前超节点的面板 $L_{US}^{(k)}$。
- **运算量:** $\approx n_u \cdot n_s^2$ FLOPs

---

### 3. 三角求解阶段 (Triangular Solve Stage)

**1) sn_forward_solve** (前向代换)
- **输入:** `b` ($b$, $[n]$) / **输出:** `y` ($y$, $[n]$)
- **数学公式:** $L y = b$
  - 含义: 利用前面计算出来的下三角矩阵 $L$，通过前向代换求解中间变量 $y$。
- **运算量:** $\approx 2 \cdot nnz$ FLOPs

**2) sn_backward_solve** (后向代换)
- **输入:** `y` ($y$, $[n]$) / **输出:** `x` ($x$, $[n]$)
- **数学公式:** $L^T x = y$
  - 含义: 利用 $L$ 的转置（上三角矩阵），通过后向代换求解最终未知向量 $x$。
- **运算量:** $\approx 2 \cdot nnz$ FLOPs