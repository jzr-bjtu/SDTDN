import argparse

import networkx as nx
import pandas as pd

from network_distance import DATA_PATH, load_genes


PAIR_COLUMNS = ["Disease_1", "Disease_2"]


def select_edges(network, distances, genes, threshold):
    edges = network[network["similarity"] > threshold].merge(distances, how="left", on=PAIR_COLUMNS)
    empty = set()
    edges["shared_gene"] = [
        int(not genes.get(a, empty).isdisjoint(genes.get(b, empty)))
        for a, b in zip(edges["Disease_1"], edges["Disease_2"])
    ]
    keep = (edges["shared_gene"] == 1) | edges["min_shortest_path"].isin([1, 2])
    return edges[keep].sort_values("similarity", ascending=False)


def node_metrics(edges):
    graph = nx.from_pandas_edgelist(edges, *PAIR_COLUMNS)
    neighbors = {node: set(graph[node]) for node in graph}
    phi = {
        node: sum(
            len(neighbors[other] - adjacent - {node}) / (len(neighbors[other]) - 1)
            for other in adjacent if len(neighbors[other]) > 1
        )
        for node, adjacent in neighbors.items()
    }
    nodes = pd.DataFrame({
        "degree": dict(graph.degree),
        "phi": phi,
        "betweenness": nx.betweenness_centrality(graph),
    }).rename_axis("ICD")
    for name in ("phi", "betweenness"):
        values = nodes[name]
        nodes[f"{name}_z"] = (values - values.mean()) / values.std(ddof=1)
    return nodes.sort_values(["phi", "ICD"], ascending=[False, True])


def run(hospital, threshold=0.02):
    path = DATA_PATH / "结果" / hospital / "SDTDN"
    network = pd.read_csv(path / "original" / "sim_orig.csv", dtype=dict.fromkeys(PAIR_COLUMNS, str))
    distances = pd.read_csv(
        DATA_PATH / "结果" / "PPI" / "disease_distances.csv",
        usecols=[*PAIR_COLUMNS, "min_shortest_path"],
        dtype=dict.fromkeys(PAIR_COLUMNS, str),
    )
    genes = load_genes(DATA_PATH / "PPI" / "ICD-genes.xlsx")
    edges = select_edges(network, distances, genes, threshold)
    nodes = node_metrics(edges)
    output = path / "topology"
    output.mkdir(parents=True, exist_ok=True)
    edges.to_csv(output / "edges.csv", index=False)
    nodes.to_csv(output / "nodes.csv")
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="计算 SDTDN 节点多样性和介数中心性")
    parser.add_argument("--hospital", choices=["广安门", "重庆"], default="广安门")
    parser.add_argument("--threshold", type=float, default=0.02)
    args = parser.parse_args()
    print(run(args.hospital, args.threshold))
