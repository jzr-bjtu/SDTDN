import argparse
from collections import Counter

import pandas as pd
from sklearn.metrics.pairwise import cosine_similarity

from disease_similarity_by_wp import HOSPITAL_INPUTS, Similarity, result_directory


def efficacy_intensity(source, diseases):
    effects = pd.read_excel(
        source.hospital_dir / '中药-功效矩阵.xlsx', sheet_name='中药-功效矩阵', index_col='中药名称'
    )
    aliases = {}
    if source.hospital == '重庆':
        names = pd.read_excel(
            source.hospital_dir / '重庆市-0904-中药&功效规范.xlsx',
            usecols=['原始中药名称', '中药名称_去剂量', '中药名称_处理', '中药规范'],
        )
        aliases = names.melt(id_vars='中药规范').set_index('value')['中药规范'].to_dict()

    counts = {disease: Counter() for disease in diseases}
    for record_id, diagnoses, herbs in source.read_records():
        if not record_id or not herbs:
            continue
        herbs = [aliases.get(herb, herb) for herb in herbs]
        for disease in diagnoses:
            if disease in counts:
                counts[disease].update(herbs)
    frequencies = pd.DataFrame(counts).T.reindex(columns=effects.index).fillna(0).astype(int)
    return frequencies @ effects


def run(hospital):
    network_path = result_directory(hospital, 'SDTDN')
    pairs = pd.read_csv(network_path / 'original' / 'sim_orig.csv', dtype={'Disease_1': str, 'Disease_2': str})
    diseases = sorted(set(pairs['Disease_1']) | set(pairs['Disease_2']))
    intensity = efficacy_intensity(Similarity(hospital, '中药'), diseases)
    proportions = intensity.div(intensity.sum(axis=1), axis=0).fillna(0)
    centered = proportions - proportions.mean()
    scores = cosine_similarity(centered).clip(-1, 1)
    rows = centered.index.get_indexer(pairs['Disease_1'])
    cols = centered.index.get_indexer(pairs['Disease_2'])
    pairs['efficacy_similarity'] = scores[rows, cols]

    output = network_path / 'efficacy'
    output.mkdir(parents=True, exist_ok=True)
    intensity.to_csv(output / 'intensity.csv', index_label='Disease')
    centered.to_csv(output / 'centered.csv', index_label='Disease')
    pairs.to_csv(output / 'similarity.csv', index=False)
    return output


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='计算 SDTDN 疾病对的中药功效中心化余弦相似度')
    parser.add_argument('--hospital', choices=HOSPITAL_INPUTS, default='广安门')
    print(run(parser.parse_args().hospital))
