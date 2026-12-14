import argparse
import json
import mmap
import re
from pathlib import Path

import numpy as np
import pandas as pd


DATA_PATH = Path(__file__).resolve().parents[2] / 'data'
UNREACHABLE = np.iinfo(np.uint16).max


def load_genes(path):
    table = pd.read_excel(path, usecols=['ICD', '合并两个数据库的基因'], dtype=str).dropna()
    genes = {}
    for disease, names in table[['ICD', '合并两个数据库的基因']].itertuples(index=False, name=None):
        genes.setdefault(disease.strip(), set()).update(g.strip() for g in names.split('|') if g.strip())
    return genes


def load_distances(path, size):
    distances = np.full((size, size), UNREACHABLE, dtype=np.uint16)
    with path.open('rb') as source, mmap.mmap(source.fileno(), 0, access=mmap.ACCESS_READ) as cache:
        for match in re.finditer(rb'"(\d+)"\s*:\s*(\{[^{}]*\})', cache):
            index = int(match[1])
            row = json.loads(match[2])
            columns = np.fromiter(row, dtype=np.intp)
            distances[index, columns] = distances[columns, index] = np.fromiter(row.values(), dtype=np.uint16)
    np.fill_diagonal(distances, UNREACHABLE)
    return distances


def disease_distances(diseases, groups, distances):
    n = len(groups)
    nearest = np.empty((n, len(distances)), dtype=distances.dtype)
    internal = np.full(n, np.nan)
    for i, ids in enumerate(groups):
        nearest[i] = distances[ids].min(axis=0, initial=UNREACHABLE)
        within = nearest[i, ids]
        within = within[within != UNREACHABLE]
        if len(ids) == 1:
            internal[i] = 0
        elif len(within):
            internal[i] = within.mean()
        nearest[i, ids] = 0

    directed = np.full((n, n), np.nan)
    shortest = np.empty((n, n))
    for i, ids in enumerate(groups):
        values = nearest[:, ids]
        shortest[i] = values.min(axis=1, initial=UNREACHABLE)
        reachable = values != UNREACHABLE
        counts = reachable.sum(axis=1)
        np.divide(values.sum(axis=1, where=reachable), counts, out=directed[i], where=counts > 0)
    shortest[shortest == UNREACHABLE] = np.nan

    a, b = np.triu_indices(n, 1)
    d_ab = (directed[a, b] + directed[b, a]) / 2
    return pd.DataFrame({
        'Disease_1': diseases[a],
        'Disease_2': diseases[b],
        'min_shortest_path': pd.array(shortest[a, b], dtype='Int64'),
        'd_a': internal[a],
        'd_b': internal[b],
        'd_ab': d_ab,
        's_ab': d_ab - (internal[a] + internal[b]) / 2,
    })


def run(data_path):
    ppi = data_path / '数据' / '数据处理_01_PPI网络'
    output = data_path / '结果' / 'PPI'
    output.mkdir(parents=True, exist_ok=True)
    genes = load_genes(data_path / 'PPI' / 'ICD-genes.xlsx')
    gene_ids = json.loads((ppi / 'gene2id.dict').read_text(encoding='utf-8'))
    diseases = np.array(sorted(genes))
    groups = [np.array([gene_ids[g] for g in genes[d] if g in gene_ids], dtype=np.intp) for d in diseases]
    pd.DataFrame({
        'ICD': diseases,
        'gene_count': [len(genes[d]) for d in diseases],
        'ppi_gene_count': [len(group) for group in groups],
        'genes': ['|'.join(sorted(genes[d])) for d in diseases],
    }).to_csv(output / 'disease_genes.csv', index=False)
    distances = load_distances(ppi / 'ppi_distance.json', max(map(int, gene_ids.values())) + 1)
    pairs = disease_distances(diseases, groups, distances)
    pairs.to_csv(output / 'disease_distances.csv', index=False)
    print(output)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='计算疾病基因集合的 PPI 最短路径、Dab 和 Sab')
    parser.add_argument('--data-dir', type=Path, default=DATA_PATH)
    run(parser.parse_args().data_dir)
