import argparse
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

from disease_similarity_by_wp import DATA_PATH, FEATURE_COLUMNS, HOSPITAL_INPUTS, result_directory


PAIR_COLUMNS = ["Disease_1", "Disease_2"]
GENE_FIELDS = ("disease_A_ID", "disease_B_ID", "disease_A_genes_count", "disease_B_genes_count", "Jaccard")
FEATURE_KEYS = {"证候": "syn", "中药": "herb", "中药功效": "efficacy", "靶点": "target"}
MAIN_BINS = np.array([0, 0.02, 0.04, 0.06, 0.08, 0.1, 0.2, 0.3, 0.4, 0.5, 1])
LOW_BINS = np.arange(1, 21) / 1000


def order_pairs(frame):
    first, second = (frame[column] for column in PAIR_COLUMNS)
    in_order = first <= second
    return frame.assign(Disease_1=first.where(in_order, second), Disease_2=second.where(in_order, first))


def read_network(path, score="similarity"):
    network = pd.read_csv(path, usecols=[*PAIR_COLUMNS, score], dtype=dict.fromkeys(PAIR_COLUMNS, str))
    return order_pairs(network.rename(columns={score: "similarity"})).drop_duplicates(PAIR_COLUMNS, keep="last")


def gene_similarities(path, diseases, min_genes):
    disease_names = {json.dumps(str(disease), ensure_ascii=False): disease for disease in diseases}
    prefixes = tuple(f'    "{field}":' for field in GENE_FIELDS)
    rows, values = [], {}
    with path.open(encoding="utf-8") as source:
        for line in source:
            if line.startswith(prefixes):
                key, value = line.strip().split(":", 1)
                values[key[1:-1]] = value.strip().rstrip(",")
            elif line.startswith("  }"):
                first, second, count_a, count_b, score = (values[field] for field in GENE_FIELDS)
                if first in disease_names and second in disease_names and min(int(count_a), int(count_b)) >= min_genes:
                    rows.append((disease_names[first], disease_names[second], float(score)))
                values.clear()
    return order_pairs(pd.DataFrame(rows, columns=[*PAIR_COLUMNS, "gene"])).drop_duplicates(
        PAIR_COLUMNS, keep="last"
    )


def bin_metadata(edges):
    starts = np.r_[0, edges[:-1]]
    labels = [f"({start:.3f}, {end:.3f}]" for start, end in zip(starts, edges)]
    if edges[0] == 0:
        labels[0] = "[0.000, 0.000]"
    return pd.DataFrame({"区间": labels, "中心点": ((starts + edges) / 2).round(4)})


def binned_values(network, edges):
    if edges[0] > 0:
        network = network[network["similarity"] > 0]
    indices = np.searchsorted(edges, network["similarity"], side="left")
    groups = network.groupby(indices)["gene"]
    values = {index: group.to_numpy() for index, group in groups}
    return [values.get(index, np.empty(0)) for index in range(len(edges))]


class Analysis:
    def __init__(self, hospital="广安门", feature="证候", min_genes=0):
        self.path = result_directory(hospital, feature)
        self.out = self.path / "out"
        self.feature = feature
        self.feature_key = FEATURE_KEYS[feature]
        self.prefix = f"Jaccard-{self.feature_key}"
        self.min_genes = min_genes

    def summarize(self, values, edges, empty=np.nan):
        summary = bin_metadata(edges)
        nonzero = [group[group != 0] for group in values]
        summary[f"{self.feature}边数"] = [len(group) for group in values]
        summary["基因边数"] = [len(group) for group in nonzero]
        for name, groups in ((self.prefix, values), ("Jaccard-gene", nonzero)):
            summary[f"{name}-mean"] = [group.mean() if len(group) else empty for group in groups]
            summary[f"{name}-std"] = [group.std(ddof=1) if len(group) > 1 else empty for group in groups]
        return summary.round(6)

    def save_plot(self, name, ylabel, series):
        frame = series[0][0]
        locations = np.arange(len(frame))
        width = 0.7 / len(series)
        figure, axis = plt.subplots(figsize=(max(10, len(frame) * 0.7), 5))
        for i, (frame, prefix, label) in enumerate(series):
            offset = (i - (len(series) - 1) / 2) * width
            axis.bar(
                locations + offset, frame[f"{prefix}-mean"].fillna(0), width,
                yerr=frame[f"{prefix}-std"].fillna(0), capsize=3, label=label
            )
        axis.set_xticks(locations, frame["区间"], rotation=45, ha="right")
        axis.set(xlabel="Disease similarity interval", ylabel=ylabel)
        axis.grid(axis="y", alpha=0.3)
        if len(series) > 1:
            axis.legend()
        figure.tight_layout()
        figure.savefig(self.out / f"{name}.png", dpi=300)
        plt.close(figure)

    def save_distribution(self, table, suffix):
        table.to_excel(self.out / f"distribution_{suffix}.xlsx", index=False)
        feature_series = (table, self.prefix, "All pairs")
        gene_series = (table, "Jaccard-gene", "Pairs with shared genes")
        self.save_plot(f"jaccard_{self.feature_key}_{suffix}", self.prefix, [feature_series])
        self.save_plot(f"jaccard_gene_{suffix}", "Jaccard-gene", [gene_series])
        self.save_plot(f"jaccard_both_{suffix}", "Gene Jaccard", [feature_series, gene_series])

    def summarize_random(self, tables):
        table = pd.concat(tables, ignore_index=True)
        table.to_excel(self.out / "distribution_rand_each.xlsx", index=False)
        grouped = table.groupby(["区间", "中心点"], sort=False, as_index=False)
        result = grouped[[f"{self.feature}边数", "基因边数"]].mean()
        for prefix in (self.prefix, "Jaccard-gene"):
            means = grouped[f"{prefix}-mean"]
            result[f"{prefix}-mean"] = means.mean().iloc[:, -1]
            result[f"{prefix}-std"] = means.std().iloc[:, -1].fillna(0)
        return result.round(6)

    def compare(self, original, random, original_bins, random_bins):
        comparison = original.merge(random, on=["区间", "中心点"], suffixes=("_orig", "_rand"))
        results = [
            mannwhitneyu(values, pooled, alternative="two-sided") if len(values) and len(pooled) else (np.nan, np.nan)
            for values, pooled in zip(original_bins, map(np.concatenate, zip(*random_bins)))
        ]
        statistic, p_values = zip(*results)
        comparison["Mann-Whitney-U"] = np.round(statistic, 4)
        comparison["Mann-Whitney-p"] = [
            np.nan if np.isnan(value) else f"{value:.2E}" if value else "1.00E-324" for value in p_values
        ]
        comparison["显著性"] = np.select(
            [
                np.isnan(p_values), np.less(p_values, 0.001), np.less(p_values, 0.01), np.less(p_values, 0.05),
            ],
            ["", "***", "**", "*"],
            default="ns",
        )
        comparison.to_excel(self.out / "compare_distribution.xlsx", index=False)
        for key, prefix in ((self.feature_key, self.prefix), ("gene", "Jaccard-gene")):
            self.save_plot(f"compare_jaccard_{key}", prefix,
                           [(original, prefix, "Original network"), (random, prefix, "Random networks")])

    def run(self):
        self.out.mkdir(parents=True, exist_ok=True)
        if self.feature == "靶点":
            network = read_network(self.path / "disease_targets_similarity.csv", "jaccard_similarity")
        else:
            network = read_network(self.path / "original" / "sim_orig.csv")
        diseases = pd.unique(network[PAIR_COLUMNS].to_numpy().ravel())
        genes = gene_similarities(DATA_PATH / "PPI" / "disease_similarity.json", diseases, self.min_genes)
        original = network.merge(genes, on=PAIR_COLUMNS)
        original_bins = binned_values(original, MAIN_BINS)
        original_table = self.summarize(original_bins, MAIN_BINS, empty=0)
        self.save_distribution(original_table, "orig")
        self.save_distribution(self.summarize(binned_values(original, LOW_BINS), LOW_BINS, empty=0), "orig(low_sim)")

        paths = sorted(self.path.glob("random/*/sim_rand.csv"), key=lambda path: int(path.parent.name))
        if not paths:
            return
        random_bins, tables = [], []
        for path in paths:
            random = read_network(path).merge(genes, on=PAIR_COLUMNS)
            values = binned_values(random, MAIN_BINS)
            random_bins.append(values)
            sample = self.summarize(values, MAIN_BINS)
            sample.insert(0, "随机样本ID", path.parent.name)
            tables.append(sample)
        random_table = self.summarize_random(tables)
        self.save_distribution(random_table, "rand")
        self.compare(original_table, random_table, original_bins, random_bins)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="疾病相似度分箱统计和绘图")
    parser.add_argument("--hospital", choices=HOSPITAL_INPUTS, default="广安门")
    parser.add_argument("--feature", choices=FEATURE_COLUMNS, default="证候")
    parser.add_argument("--min-genes", type=int, default=0)
    args = parser.parse_args()
    Analysis(args.hospital, args.feature, args.min_genes).run()
