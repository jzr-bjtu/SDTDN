import argparse

import numpy as np

from disease_similarity_by_wp import HOSPITAL_INPUTS, PAIR_COLUMNS, random_networks, read_network, result_directory


def fuse(syndrome_path, herb_path, output):
    syndrome = read_network(syndrome_path, positive_only=True)
    herbs = read_network(herb_path, positive_only=True)
    pairs = syndrome.merge(herbs, on=PAIR_COLUMNS, suffixes=('_syn', '_herb'))
    pairs['similarity'] = np.sqrt(pairs.pop('similarity_syn') * pairs.pop('similarity_herb'))
    output.parent.mkdir(parents=True, exist_ok=True)
    pairs.to_csv(output, index=False, columns=[*PAIR_COLUMNS, 'similarity'])
    print(f'{output}  {len(pairs):,} 条边')


def build_sdtdn(hospital, num_rands=None):
    syndrome = result_directory(hospital, '证候')
    herbs = result_directory(hospital, '中药')
    network = result_directory(hospital, 'SDTDN')
    original = 'original/sim_orig.csv'
    fuse(syndrome / original, herbs / original, network / original)

    syn_random = random_networks(syndrome, num_rands)
    herb_random = random_networks(herbs, num_rands)
    for i in sorted(syn_random.keys() & herb_random.keys()):
        fuse(syn_random[i], herb_random[i], network / 'random' / str(i) / 'sim_rand.csv')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='按疾病对融合证候与中药相似度，构建辨证论治网络')
    parser.add_argument('--hospital', choices=HOSPITAL_INPUTS, default='广安门')
    parser.add_argument('--num-rands', type=int, help='只融合编号小于该值的随机网络')
    args = parser.parse_args()
    build_sdtdn(args.hospital, args.num_rands)
