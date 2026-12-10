import argparse
import os
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import norm
from sklearn.feature_extraction.text import TfidfTransformer
from sklearn.metrics.pairwise import cosine_similarity
from tqdm import tqdm


DATA_PATH = Path(__file__).resolve().parents[1] / 'data'
HOSPITAL_INPUTS = {
    '广安门': ('gam.xlsx', '主诊断数据'),
    '重庆': ('chongqing.xlsx', 'Sheet1'),
}
FEATURE_COLUMNS = {
    '证候': '中医证候 ICD',
    '中药': '中药名称',
    '中药功效': '中药名称',
    '靶点': '西药和中成药DrugBank_ID',
}
DISEASE_COLUMN = '西医疾病 ICD'


def result_directory(hospital, feature):
    return DATA_PATH / '结果' / hospital / f'基于{feature}的疾病相似度'



class Syndrome:
    def __init__(
        self,
        data_path: str = '../data/output/syn_sim_cache',
        weights: Optional[Dict[int, float]] = None,
        similarity_mode: str = 'wp',
        decay_mode: Optional[str] = 'alpha',
    ):
        self.data_path = data_path
        self.weights = weights
        self.decay_mode = decay_mode
        self.similarity_mode = similarity_mode

    def _split(self, code: str) -> List[str]:
        segs = code.split('.') if code else []
        if len(segs) > 0:
            segs = segs[1:]
        return segs

    def _depth(self, code: str) -> float:
        segs = self._split(code)
        if not self.weights:
            return float(len(segs))
        return float(sum(self.weights.get(i+1, 1.0) for i in range(len(segs))))

    def _lca_depth(self, c1: str, c2: str) -> float:
        s_1, s_2 = self._split(c1), self._split(c2)

        k = 0
        for a, b in zip(s_1, s_2):
            if a == b:
                k += 1
            else:
                break

        if not self.weights:
            return float(k)
        return float(sum(self.weights.get(i+1, 1.0) for i in range(k)))

    def _wp_sim(self, c1: str, c2: str) -> float:
        """ Wu–Palmer 相似度，两个都空→0；相同非空→1；无公共前缀→0 """
        s_1, s_2 = self._split(c1), self._split(c2)
        if not s_1 and not s_2:
            return 0.0
        if c1 == c2:
            return 1.0

        d = self._lca_depth(c1, c2)
        base = 2 * d / (self._depth(c1) + self._depth(c2))

        # # 1. 证候大类（不衰减）
        # if d <= 2:
        #     return 0.0
        #
        # # 2. 机制层（衰减扩散）
        # if 3 <= d <= 4:
        #     if self.decay_mode == "alpha":
        #         return base * 0.3
        #     elif self.decay_mode == "square":
        #         return base ** 2
        #     else:
        #         return base

        return float(base)

    def syndrome_sim_matrix(
        self,
        syndromes: List[str],
        cache_name: str = None,
        save_as_csv: bool = False,
        syndrome_to_diseases: Optional[Dict[str, set]] = None,
        require_shared_disease: bool = False,
        save_csv_name: str = 'orig_syn_sim.csv'
    ) -> np.ndarray:
        os.makedirs(self.data_path, exist_ok=True)

        if cache_name is not None:
            cache_path = os.path.join(self.data_path, cache_name)
            if os.path.exists(cache_path):
                log = '全局' if cache_name == 'vocab.npy' else '临床'
                print(f"已加载{log}证候相似度矩阵")
                return np.load(cache_path)

        n = len(syndromes)
        S = np.zeros((n, n), dtype=float)
        rows = []
        for i in tqdm(range(n), desc="Computing syndrome sim matrix"):
            s1 = syndromes[i]
            d1 = syndrome_to_diseases.get(s1, set()) if syndrome_to_diseases is not None else None

            for j in range(i, n):
                s2 = syndromes[j]
                sim = self._wp_sim(s1, s2)

                if require_shared_disease:
                    d2 = syndrome_to_diseases.get(s2, set()) if syndrome_to_diseases is not None else None

                    if i != j:
                        shared = len(d1 & d2) > 0
                        if not shared and sim < 0.5:
                            sim = 0.0
                        # if not shared:
                        #     sim = 0.0

                sim = np.clip(sim, 0.0, 1.0)
                S[i, j] = S[j, i] = sim

                if save_as_csv and i != j:
                    rows.append([s1, s2, round(sim, 6)])

        if cache_name is not None:
            np.save(cache_path, S)

        if save_as_csv:
            df = pd.DataFrame(rows, columns=['Source', 'Target', 'Weight'])
            df = df.sort_values('Weight', ascending=False)
            df.to_csv(
                f'{self.data_path}/{save_csv_name}',
                index=False
            )
        return S


class Similarity:
    def __init__(self, hospital, feature, n_permutations=100, num_rands=10, p_value=0.05, z_threshold=3.0):
        self.hospital = hospital
        self.feature = feature
        self.n_permutations = n_permutations
        self.num_rands = num_rands
        self.p_value = p_value
        self.z_threshold = z_threshold
        self.hospital_dir = DATA_PATH / '数据' / '医院数据' / hospital
        self.output_dir = result_directory(hospital, feature)
        self.label = {'证候': 'Syndrome', '中药': 'Herb', '中药功效': 'Herb', '靶点': 'Drug'}[feature]

    @staticmethod
    def split_items(value):
        items = (item.strip() for item in value.split('|'))
        return tuple(dict.fromkeys(item for item in items if item and item != '/'))

    def read_records(self):
        filename, sheet = HOSPITAL_INPUTS[self.hospital]
        columns = ['RECORD_ID', DISEASE_COLUMN, FEATURE_COLUMNS[self.feature]]
        frame = pd.read_excel(self.hospital_dir / filename, sheet_name=sheet, usecols=columns, dtype=str)
        records = [
            (record_id, self.split_items(diseases), self.split_items(features))
            for record_id, diseases, features in frame[columns].fillna('').itertuples(index=False, name=None)
        ]
        if self.feature == '靶点':
            records = [row for row in records if row[0] and row[1] and row[2]]
        return records

    @staticmethod
    def encode_visits(visits):
        labels = np.array(sorted({item for visit in visits for item in visit}), dtype=str)
        indices = {name: i for i, name in enumerate(labels)}
        counts = np.array([len(visit) for visit in visits], dtype=np.int32)
        rows = np.repeat(np.arange(len(visits), dtype=np.int32), counts)
        values = np.fromiter((indices[item] for visit in visits for item in visit), dtype=np.int32)
        return labels, rows, values

    @staticmethod
    def presence(rows, values, size):
        matrix = sparse.csr_matrix((np.ones(len(values), dtype=np.float32), (rows, values)), shape=size)
        matrix.data.fill(1)
        return matrix

    @staticmethod
    def frequencies(matrix):
        return np.asarray(matrix.sum(axis=0), dtype=np.int64).ravel()

    @staticmethod
    def chi_square(observed, left_frequency, right_frequency, total):
        observed = np.asarray(observed, dtype=np.float64)
        left = np.asarray(left_frequency, dtype=np.float64)
        right = np.asarray(right_frequency, dtype=np.float64)
        difference = np.maximum(np.abs(total * observed - left * right) - total / 2, 0)
        denominator = left * (total - left) * right * (total - right)
        return np.divide(total * difference ** 2, denominator, out=np.zeros_like(difference), where=denominator > 0)

    @staticmethod
    def format_p_value(log_p):
        if log_p == 0:
            return '1.00E+00'
        log10_p = log_p / np.log(10.0)
        exponent = int(np.floor(log10_p))
        mantissa = 10 ** (log10_p - exponent)
        if mantissa >= 9.995:
            mantissa /= 10
            exponent += 1
        return f'{mantissa:.2f}E{exponent:+03d}'

    def permutation_statistics(self, observed, d_visits, f_visits, d_rows, d_values, f_rows, f_values):
        rng = np.random.default_rng(42)
        total = np.zeros(observed.shape)
        squares = np.zeros(observed.shape)
        for _ in tqdm(range(self.n_permutations), desc='置换检验'):
            d_permuted = self.presence(d_rows, rng.permutation(d_values), d_visits.shape)
            f_permuted = self.presence(f_rows, rng.permutation(f_values), f_visits.shape)
            counts = (d_permuted.T @ f_permuted).toarray().astype(np.float64)
            total += counts
            squares += counts ** 2
        expected = total / self.n_permutations
        std = np.sqrt(np.maximum(squares / self.n_permutations - expected ** 2, 0))
        z = np.divide(observed - expected, std, out=np.zeros_like(std), where=std > 1e-12)
        return expected, std, z

    def efficacy_projection(self, features):
        matrix = pd.read_excel(self.hospital_dir / '中药-功效矩阵.xlsx', sheet_name='中药-功效矩阵')
        matrix = matrix.groupby('中药名称', sort=False).max()
        if self.hospital == '重庆':
            aliases = pd.read_excel(
                self.hospital_dir / '重庆市-0904-中药&功效规范.xlsx',
                usecols=['中药名称_处理', '中药规范'],
            ).dropna().drop_duplicates('中药名称_处理').set_index('中药名称_处理')['中药规范']
            features = [aliases.get(herb, herb) for herb in features]
        return matrix.reindex(features, fill_value=0).fillna(0).to_numpy(dtype=np.float32), matrix.columns.to_numpy()

    def save_vectors(self, folder, prefix, vectors, diseases, features, label):
        frame = pd.DataFrame(vectors, index=pd.Index(diseases, name='Disease'), columns=features)
        wide = frame.assign(non_zero_count=(frame > 0).sum(axis=1), total_count=len(features))
        wide[['non_zero_count', 'total_count', *features]].to_csv(folder / f'{prefix}_tfidf_wide.csv')
        long = frame.reset_index().melt(id_vars='Disease', var_name=label, value_name='tfidf')
        long.sort_values('tfidf', ascending=False).to_csv(folder / f'{prefix}_tfidf_long.csv', index=False)

    def save_network(self, folder, stem, counts, diseases, features, projection):
        folder.mkdir(parents=True, exist_ok=True)
        feature_vectors = TfidfTransformer().fit_transform(counts.T).T.toarray().astype(np.float32)
        vectors, vector_features, label = feature_vectors, features, self.label
        if projection is not None:
            mapping, vector_features = projection
            vectors = feature_vectors @ mapping
            label = 'Efficacy'
            self.save_vectors(folder, 'weighted_herb', feature_vectors, diseases, features, 'Herb')
        self.save_vectors(folder, 'weighted', vectors, diseases, vector_features, label)

        pair_rows, pair_cols = np.triu_indices(len(diseases), k=1)
        scores = cosine_similarity(vectors)[pair_rows, pair_cols].clip(0, 1)
        pairs = pd.DataFrame({
            'Disease_1': diseases[pair_rows],
            'Disease_2': diseases[pair_cols],
            'similarity': scores,
        }).sort_values('similarity', ascending=False)
        pairs.to_csv(folder / f'{stem}.csv', index=False)
        pairs[pairs['similarity'] > 0].to_csv(folder / f'{stem}(gt_0).csv', index=False)
        return pairs, pair_rows, pair_cols, scores, feature_vectors

    def save_cooccurrence(self, folder, diseases, features, counts, d_freq, f_freq):
        pd.DataFrame({'disease': diseases, 'freq': d_freq}).sort_values(
            'freq', ascending=False
        ).to_csv(folder / 'd_freqs.csv', index=False)
        pd.DataFrame({self.label.lower(): features, 'freq': f_freq}).sort_values(
            'freq', ascending=False
        ).to_csv(folder / 's_freqs.csv', index=False)
        d, f = np.nonzero(counts)
        pd.DataFrame({'Disease': diseases[d], self.label: features[f], 'co_freq': counts[d, f].astype(int)}).sort_values(
            'co_freq', ascending=False
        ).to_csv(folder / 'co_freqs.csv', index=False)

    def save_associations(self, folder, diseases, features, observed, expected, z, chi, significant, weights):
        d, f = np.nonzero(observed)
        chi_p = np.log(2.0) + norm.logsf(np.sqrt(chi[d, f]))
        z_p = norm.logsf(z[d, f])
        pairs = pd.DataFrame({'disease': diseases[d], 'syndrome': features[f]})
        pairs.assign(chi2=chi[d, f], p_val=[self.format_p_value(p) for p in chi_p]).to_csv(
            folder / 'chi2_result.csv', index=False
        )
        pairs.assign(
            Observed=observed[d, f].astype(int),
            expected=expected[d, f],
            Z_score=z[d, f],
            p_val=[self.format_p_value(p) for p in z_p],
        ).to_csv(folder / 'zscore_result.csv', index=False)

        if self.feature in ('证候', '中药'):
            hits = significant[d, f]
            d, f = d[hits], f[hits]
            counts = observed[d, f].astype(int)
            pd.DataFrame({
                'Disease': diseases[d],
                self.label: features[f],
                'co_freq': counts,
                'Observed': counts,
                'expected': expected[d, f],
                'Z_score': z[d, f],
                'Z_P_value': [self.format_p_value(p) for p in z_p[hits]],
                'chi2': chi[d, f],
                'Chi2_P_value': [self.format_p_value(p) for p in chi_p[hits]],
                'tfidf': weights[d, f],
            }).to_csv(self.output_dir.parent / f'疾病-{self.feature}显著关系.csv', index=False)

    def save_disease_associations(self, folder, pairs, rows, cols, scores, visits, frequency):
        positive = scores > 0
        rows, cols = rows[positive], cols[positive]
        shared = (visits.T @ visits).toarray()[rows, cols]
        chi = self.chi_square(shared, frequency[rows], frequency[cols], visits.shape[0])
        selected = np.flatnonzero(positive)[2 * norm.sf(np.sqrt(chi)) <= self.p_value]
        pairs[pairs.index.isin(selected)].to_csv(folder / 'sim_orig(chi2_filter).csv', index=False)

    def random_feature_space(self, features):
        if self.feature == '证候':
            catalog = DATA_PATH / '数据' / '2020年《中医病证分类与代码》等4项标准新旧版本映射表.xlsx'
            vocabulary = pd.read_excel(catalog, sheet_name='中医证候映射表', usecols=['中医证候名代码（修订版）'])
            labels = np.array(sorted(vocabulary.iloc[:, 0].dropna().unique()))
            return labels, pd.Index(labels).get_indexer(features)
        return features, np.arange(len(features), dtype=np.int32)

    def save_random_networks(self, diseases, features, visits, f_rows, f_values, projection):
        labels, relabel = self.random_feature_space(features)
        d_freq = self.frequencies(visits)
        for index in tqdm(range(self.num_rands), desc='随机网络'):
            permutation = np.random.default_rng(index).permutation(f_values)
            columns = relabel[permutation]
            included = columns >= 0
            random_visits = self.presence(f_rows[included], columns[included], (visits.shape[0], len(labels)))
            counts = (visits.T @ random_visits).toarray()
            folder = self.output_dir / 'random' / str(index)
            self.save_network(folder, 'sim_rand', counts, diseases, labels, projection)
            self.save_cooccurrence(folder, diseases, labels, counts, d_freq, self.frequencies(random_visits))

    def save_targets(
        self, diseases, features, observed, expected, std, z, chi2, chi2_p, disease_freq, feature_freq
    ):
        self.output_dir.mkdir(parents=True, exist_ok=True)
        row, col = np.nonzero(observed)
        z_scores = z[row, col]
        chi2_values = chi2[row, col]
        links = pd.DataFrame({
            'Disease_ICD': diseases[row],
            'DrugBank_ID': features[col],
            'Observed': observed[row, col].astype(int),
            'Expected': expected[row, col],
            'Std': std[row, col],
            'Z_score': z_scores,
            'P_value': list(map(self.format_p_value, norm.logsf(z_scores))),
            'Chi2': chi2_values,
            'Chi2_P_value': list(map(self.format_p_value, np.log(2) + norm.logsf(np.sqrt(chi2_values)))),
            'Disease_freq': disease_freq[row].astype(int),
            'Drug_freq': feature_freq[col].astype(int),
        })
        significant_mask = (z_scores >= self.z_threshold) & (chi2_p[row, col] <= self.p_value)
        links = links.sort_values(['Z_score', 'Observed'], ascending=False)
        significant = links.loc[significant_mask[links.index]]
        links.to_csv(self.output_dir / 'disease_drug_all.csv', index=False)
        significant.to_csv(self.output_dir / 'disease_drug_significant.csv', index=False)
        for filename, key, labels, counts in (
            ('disease_freq.csv', 'Disease_ICD', diseases, disease_freq),
            ('drug_freq.csv', 'DrugBank_ID', features, feature_freq),
        ):
            frame = pd.DataFrame({key: labels, 'freq': counts.astype(int)})
            frame.sort_values('freq', ascending=False).to_csv(self.output_dir / filename, index=False)

        mapping = pd.read_csv(
            DATA_PATH / '数据' / '医院数据' / 'drug_target.csv',
            usecols=['drugbank-id', 'target-id'], dtype=str,
        ).dropna().drop_duplicates()
        mapped = significant[['Disease_ICD', 'DrugBank_ID']].merge(
            mapping, left_on='DrugBank_ID', right_on='drugbank-id'
        )
        targets = mapped.groupby('Disease_ICD').agg(
            DrugBank_IDs=('DrugBank_ID', lambda values: '|'.join(pd.unique(values))),
            Target_IDs=('target-id', lambda values: '|'.join(pd.unique(values))),
        )
        targets.to_csv(self.output_dir / 'disease_target.csv')
        self.save_target_similarity(mapped[['Disease_ICD', 'target-id']].drop_duplicates())

    def save_target_similarity(self, links):
        disease_rows, diseases = pd.factorize(links['Disease_ICD'], sort=True)
        target_cols, targets = pd.factorize(links['target-id'])
        matrix = sparse.csr_matrix(
            (np.ones(len(links), dtype=np.int32), (disease_rows, target_cols)),
            shape=(len(diseases), len(targets)),
        )
        overlap = sparse.triu(matrix @ matrix.T, k=1, format='coo')
        counts = np.diff(matrix.indptr)
        union = counts[overlap.row] + counts[overlap.col] - overlap.data
        similarities = pd.DataFrame({
            'Disease_1': diseases[overlap.row],
            'Disease_2': diseases[overlap.col],
            'shared_target_count': overlap.data,
            'union_target_count': union,
            'jaccard_similarity': overlap.data / union,
        }).sort_values(['jaccard_similarity', 'shared_target_count'], ascending=False)
        similarities.to_csv(self.output_dir / 'disease_targets_similarity.csv', index=False)

    def run(self):
        records = self.read_records()
        _, disease_visits, feature_visits = zip(*records)
        diseases, d_rows, d_values = self.encode_visits(disease_visits)
        features, f_rows, f_values = self.encode_visits(feature_visits)
        d_visits = self.presence(d_rows, d_values, (len(records), len(diseases)))
        f_visits = self.presence(f_rows, f_values, (len(records), len(features)))
        observed = (d_visits.T @ f_visits).toarray()
        d_freq = self.frequencies(d_visits)
        f_freq = self.frequencies(f_visits)
        expected, std, z = self.permutation_statistics(observed, d_visits, f_visits, d_rows, d_values, f_rows, f_values)
        chi = self.chi_square(observed, d_freq[:, None], f_freq[None, :], len(records))
        chi_p = 2 * norm.sf(np.sqrt(chi))
        if self.feature == '靶点':
            self.save_targets(diseases, features, observed, expected, std, z, chi, chi_p, d_freq, f_freq)
            return self.output_dir

        significant = (observed > 0) & (z >= self.z_threshold) & (chi_p <= self.p_value)
        projection = self.efficacy_projection(features) if self.feature == '中药功效' else None
        folder = self.output_dir / 'original'
        pairs, rows, cols, scores, weights = self.save_network(
            folder, 'sim_orig', observed * significant, diseases, features, projection
        )
        self.save_cooccurrence(folder, diseases, features, observed, d_freq, f_freq)
        self.save_associations(folder, diseases, features, observed, expected, z, chi, significant, weights)
        self.save_disease_associations(folder, pairs, rows, cols, scores, d_visits, d_freq)
        if self.num_rands:
            self.save_random_networks(diseases, features, d_visits, f_rows, f_values, projection)
        return self.output_dir


def main():
    parser = argparse.ArgumentParser(description='从医院汇总表计算疾病相似度')
    parser.add_argument('--hospital', choices=HOSPITAL_INPUTS, default='广安门')
    parser.add_argument('--feature', choices=FEATURE_COLUMNS, default='证候')
    parser.add_argument('--permutations', type=int, default=100)
    parser.add_argument('--num-rands', type=int, default=10)
    parser.add_argument('--p-value', type=float, default=0.05)
    parser.add_argument('--z-threshold', type=float, default=3.0)
    args = parser.parse_args()
    analysis = Similarity(args.hospital, args.feature, args.permutations, args.num_rands, args.p_value, args.z_threshold)
    print(analysis.run())


if __name__ == '__main__':
    main()

