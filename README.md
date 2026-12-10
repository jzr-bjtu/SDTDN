<h1 align="center">辨证论治疾病相似度分析</h1>

<p align="center">
  <a href="#项目介绍">项目介绍</a> ·
  <a href="#快速开始">快速开始</a> ·
  <a href="#数据介绍">数据介绍</a> ·
  <a href="#相似度计算">相似度计算</a> ·
  <a href="#结果分析">结果分析</a>
</p>

---

## 项目介绍

本项目使用广安门医院和重庆市中医院的诊次汇总表，从中医证候、中药用药、中药功效和药物靶点四个角度计算疾病相似度。结果用于辨证论治网络（SDTDN）研究，并可与基因 Jaccard 相似度和随机网络做对照。

![基于诊次数据的疾病相似度计算框架](assets/disease-similarity-framework.png)

| 入口 | 用途 |
| --- | --- |
| [code/disease_similarity_by_wp.py](code/disease_similarity_by_wp.py) | 读取指定医院的汇总工作簿，计算疾病相似度并导出结果 |
| [code/draw.py](code/draw.py) | 对疾病相似度分箱，匹配基因相似度并生成统计表和对照图 |

## 快速开始

从项目根目录执行。项目已在 Python 3.12 上验证，Excel 读写使用 `openpyxl`。

```bash
python -m pip install numpy pandas scipy scikit-learn tqdm matplotlib openpyxl
```

以下命令以重庆证候分析为例，先计算，再对同一组结果做统计和绘图。

```bash
python code/disease_similarity_by_wp.py --hospital 重庆 --feature 证候
python code/draw.py --hospital 重庆 --feature 证候
```

<details>
<summary>参数说明</summary>

| 参数 | 适用入口 | 默认值 | 说明 |
| --- | --- | --- | --- |
| `--hospital` | 计算、绘图 | `广安门` | 选择 `广安门` 或 `重庆` |
| `--feature` | 计算、绘图 | `证候` | 选择 `证候`、`中药`、`中药功效` 或 `靶点` |
| `--permutations` | 计算 | `100` | 估计共现 Z 分数所用的置换次数 |
| `--num-rands` | 计算 | `10` | 本次生成的随机对照网络数量，适用于证候、中药和中药功效 |
| `--p-value` | 计算 | `0.05` | 卡方检验的 P 值上限 |
| `--z-threshold` | 计算 | `3.0` | 共现 Z 分数下限 |

</details>

## 相似度计算

脚本先统计疾病与当前特征在同一诊次的共现次数，并用卡方检验和置换 Z 分数筛选关联。

| 分析类型 | 计算方式 |
| --- | --- |
| 证候、中药 | 对筛选后的共现矩阵做 TF-IDF 加权，再计算疾病向量的余弦相似度 |
| 中药功效 | 将中药 TF-IDF 向量投影到功效类别，再计算功效向量的余弦相似度 |
| 靶点 | 将显著关联的 DrugBank 药物映射到靶点，按疾病汇总靶点集合，再计算 Jaccard 相似度 |

证候、中药和中药功效的随机对照保留每个诊次的疾病列表和特征数量，在诊次之间置换特征后重新计算相似度。

## 相似性结果

两图均按证候相似度分箱。左图汇总有基因相似度记录的疾病对，右图只汇总有共享基因的疾病对。

<table>
  <tr>
    <td><img src="data/结果/重庆/基于证候的疾病相似度/out/compare_jaccard_syn.png" alt="各证候相似度区间中，原始与随机网络的基因 Jaccard 对比"></td>
    <td><img src="data/结果/重庆/基于证候的疾病相似度/out/compare_jaccard_gene.png" alt="有共享基因的疾病对中，原始与随机网络的基因 Jaccard 对比"></td>
  </tr>
</table>

</details>
