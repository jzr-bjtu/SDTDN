<h1 align="center">辨证论治疾病网络（SDTDN）</h1>

<p align="center">
  <a href="#项目介绍">项目介绍</a> ·
  <a href="#快速开始">快速开始</a> ·
  <a href="#数据介绍">数据介绍</a> ·
  <a href="#相似度计算">相似度计算</a> ·
  <a href="#结果分析">结果分析</a> ·
  <a href="#补充分析">补充分析</a>
</p>

---

## 项目介绍

本项目使用广安门医院和重庆市中医院的诊次汇总表，分别计算疾病在证候和中药用药上的相似度，再取两者的几何平均，构建辨证论治网络（SDTDN）。网络中的节点代表疾病，边权反映两种疾病在辨证和用药上的相似程度。

下图展示证候、中药和药物靶点三种基础相似度的计算流程。药物靶点和中药功效用于独立分析，均不参与 SDTDN 边权计算。

![基于诊次数据的疾病相似度计算框架](assets/disease-similarity-framework.png)

| 入口 | 用途 |
| --- | --- |
| [disease_similarity_by_wp.py](code/disease_similarity_by_wp.py) | 从诊次汇总表计算证候、中药或药物靶点相似度 |
| [build_sdtdn.py](code/build_sdtdn.py) | 融合证候和中药网络，生成原始 SDTDN 和随机对照网络 |
| [efficacy_similarity.py](code/efficacy_similarity.py) | 计算中心化功效余弦相似度，与 SDTDN 边权逐对匹配 |
| [draw.py](code/draw.py) | 按单项相似度或 SDTDN 边权分箱，比较原始与随机网络的基因 Jaccard 相似度 |
| [network_distance.py](code/supplementary/network_distance.py) | 计算疾病相关基因在蛋白质相互作用网络（PPI）中的距离 |
| [network_topology.py](code/supplementary/network_topology.py) | 筛选有分子证据支持的边，计算疾病节点的度、多样性和介数中心性 |

## 快速开始

使用 Python 3.12，在项目根目录安装依赖。运行前请按[数据介绍](#数据介绍)准备对应输入。仓库仅提供分析代码、文档和示例图。

```bash
python -m pip install numpy pandas scipy scikit-learn tqdm matplotlib openpyxl networkx
```

以重庆为例，先构建两张基础网络，再融合为 SDTDN。分析广安门数据时，将各命令的 `重庆` 换为 `广安门`。

```bash
python code/disease_similarity_by_wp.py --hospital 重庆 --feature 证候
python code/disease_similarity_by_wp.py --hospital 重庆 --feature 中药
python code/build_sdtdn.py --hospital 重庆
```

建网后，功效分析与基因对照可分别运行。药物靶点分析只依赖诊次汇总表和 DrugBank 映射表。

```bash
python code/efficacy_similarity.py --hospital 重庆
python code/draw.py --hospital 重庆 --feature SDTDN
python code/disease_similarity_by_wp.py --hospital 重庆 --feature 靶点
```

<details>
<summary>参数说明</summary>

| 参数 | 适用入口 | 默认值 | 说明 |
| --- | --- | --- | --- |
| `--hospital` | 除 PPI 距离外的所有入口 | `广安门` | 选择 `广安门` 或 `重庆` |
| `--feature` | 基础计算、绘图 | `证候` | 选择 `证候`、`中药` 或 `靶点`，绘图还支持 `SDTDN` |
| `--permutations` | 基础计算 | `100` | 估计共现 Z 分数的置换次数 |
| `--num-rands` | 基础计算 | `10` | 证候和中药各自生成的随机网络数量，编号从 0 开始 |
| `--num-rands` | 融合、绘图 | 全部已有编号 | 仅读取编号小于该值的随机网络，设为 `0` 时只处理原始网络 |
| `--p-value` | 基础计算 | `0.05` | 卡方检验的 P 值上限 |
| `--z-threshold` | 基础计算 | `3.0` | 共现 Z 分数下限 |
| `--min-genes` | 绘图 | `0` | 两种疾病各自所需的最少注释基因数 |
| `--data-dir` | PPI 距离 | 项目下的 `data/` | 指定包含基因注释和 PPI 缓存的数据根目录 |
| `--threshold` | 网络拓扑 | `0.02` | 仅考虑 SDTDN 边权严格大于该值的疾病对 |

</details>

## 数据介绍

| 用途 | 本地输入 |
| --- | --- |
| 广安门诊次 | `data/数据/医院数据/广安门/gam.xlsx` 的 `主诊断数据` 工作表 |
| 重庆诊次 | `data/数据/医院数据/重庆/chongqing.xlsx` 的 `Sheet1` 工作表 |
| 证候随机网络 | `data/数据/2020年《中医病证分类与代码》等4项标准新旧版本映射表.xlsx` |
| 药物靶点 | `data/数据/医院数据/drug_target.csv` 中的 `drugbank-id` 和 `target-id` |
| 中药功效 | 各医院目录下的 `中药-功效矩阵.xlsx`，重庆另需 `重庆市-0904-中药&功效规范.xlsx` |
| 基因对照图 | `data/PPI/disease_similarity.json` 中的疾病对、基因数和 Jaccard 相似度 |

诊次表使用 `RECORD_ID`、`西医疾病 ICD` 和当前特征列（`中医证候 ICD`、`中药名称` 或 `西药和中成药DrugBank_ID`）。同一单元格中的多个编码或名称用 `|` 分隔。

## 相似度计算

计算证候、中药和靶点三种基础相似度时，脚本先统计疾病与当前特征在同一诊次的共现次数，再用卡方检验和置换 Z 分数筛选关联。

| 分析类型 | 计算方式 |
| --- | --- |
| 证候、中药 | 对筛选后的共现矩阵做 TF-IDF 加权，再计算疾病向量的余弦相似度 |
| 靶点 | 将显著关联的 DrugBank 药物映射到靶点，按疾病汇总靶点集合，再计算 Jaccard 相似度 |
| SDTDN | 按疾病编码对齐证候和中药网络，保留两个相似度均为正的疾病对 |
| 中药功效 | 按原始用药频次累加功效强度，换算为每种疾病的功效占比，减去各功效的跨疾病均值后计算余弦相似度 |

融合时，疾病对的两端顺序和输入表的行顺序均不影响匹配。SDTDN 边权为

$$
S_{\mathrm{SDT}}(i,j)=\sqrt{S_{\mathrm{syn}}(i,j)\,S_{\mathrm{herb}}(i,j)}
$$

证候和中药的随机对照固定每个诊次的疾病列表和特征槽位数，在诊次之间置换特征后重新计算相似度。融合时只配对两侧编号相同的随机网络。若减少随机网络数量，应在基础计算、融合和绘图时指定相同的 `--num-rands`，避免复用历史编号。

## 结果分析

单项结果保存在 `data/结果/<医院>/基于<特征>的疾病相似度/`。融合结果保存在 `data/结果/<医院>/SDTDN/`。

| SDTDN 相对路径 | 内容 |
| --- | --- |
| `original/sim_orig.csv` | 原始网络的 `Disease_1`、`Disease_2` 和 `similarity` |
| `random/<编号>/sim_rand.csv` | 对应编号的随机融合网络 |
| `efficacy/intensity.csv`、`efficacy/centered.csv` | 疾病功效强度矩阵和中心化占比矩阵 |
| `efficacy/similarity.csv` | 每条 SDTDN 边的权重和功效相似度 `efficacy_similarity`，后者可为负值 |
| `out/` | 基因 Jaccard 分箱统计和图表，有随机网络时另输出 Mann-Whitney U 检验结果 |
| `topology/nodes.csv`、`topology/edges.csv` | 疾病节点指标和筛选后的网络边表 |

以下示例来自 `python code/draw.py --hospital 重庆 --feature 证候`。两图均按证候相似度分箱，左图汇总有基因相似度记录的疾病对，右图只汇总有共享基因的疾病对。

<table>
  <tr>
    <td><img src="assets/compare_jaccard_syn.png" alt="各证候相似度区间中，原始与随机网络的基因 Jaccard 对比"></td>
    <td><img src="assets/compare_jaccard_gene.png" alt="有共享基因的疾病对中，原始与随机网络的基因 Jaccard 对比"></td>
  </tr>
</table>

## 补充分析

PPI 距离计算可供两院共用。完成距离计算和相应医院的 SDTDN 构建后，再运行节点分析。

```bash
python code/supplementary/network_distance.py
python code/supplementary/network_topology.py --hospital 重庆
```

距离计算读取 `data/PPI/ICD-genes.xlsx` 及 `data/数据/数据处理_01_PPI网络/` 下的 `gene2id.dict`、`ppi_distance.json`，在 `data/结果/PPI/` 生成 `disease_genes.csv` 和 `disease_distances.csv`。其中 $D_{AB}$ 是两个疾病基因集合间的双向平均最近距离，$S_{AB}=D_{AB}-(D_A+D_B)/2$ 衡量两个集合在扣除内部距离后的分离程度。

拓扑分析默认保留边权大于 0.02，且共享注释基因或 PPI 最短距离为 1 或 2 的疾病对。在筛选后的无向网络上计算节点度、节点多样性、无权介数中心性，以及后两项的 Z 分数。
