#!/usr/bin/python3
#coding: utf-8
import pandas as pd
import numpy as np
from scipy import stats
from typing import Tuple, Optional

class GeneCoexpressionAnalyzer:
    @classmethod
    def from_files(cls, file1: str, file2: str, gene_col: str = 'gene_name'):
        matrix1 = pd.read_csv(file1, sep='\t', index_col=gene_col)
        matrix2 = pd.read_csv(file2, sep='\t', index_col=gene_col)
        return cls(matrix1, matrix2)

    def __init__(self, matrix1: pd.DataFrame, matrix2: pd.DataFrame):
        self.matrix1 = matrix1
        self.matrix2 = matrix2
        self.coexpression_results = None
        self.pvalue_results = None

    def calculate_cross_matrix_correlation(self, method: str = 'pearson',
                                          min_samples: int = 10,
                                          output_file: Optional[str] = None) -> Tuple[pd.DataFrame, pd.DataFrame]:
        common_samples = list(set(self.matrix1.columns) & set(self.matrix2.columns))
        if len(common_samples) < min_samples:
            raise ValueError(f"Number of common samples ({len(common_samples)}) is less than the minimum required ({min_samples})")
        expr1 = self.matrix1[common_samples]
        expr2 = self.matrix2[common_samples]
        genes1 = expr1.index.tolist()
        genes2 = expr2.index.tolist()
        correlation_matrix = pd.DataFrame(
            np.nan,
            index=genes1,
            columns=genes2
        )
        pvalue_matrix = pd.DataFrame(
            np.nan,
            index=genes1,
            columns=genes2
        )
        if method == 'pearson':
            for gene2 in genes2:
                expr2_gene = expr2.loc[gene2].values
                corr_values = np.corrcoef(expr1.values, expr2_gene)[-1, :-1]
                correlation_matrix[gene2] = corr_values
                n = len(expr2_gene)
                t_stats = corr_values * np.sqrt((n-2) / (1 - corr_values**2))
                p_values = 2 * (1 - stats.t.cdf(np.abs(t_stats), n-2))
                pvalue_matrix[gene2] = p_values
        else:
            for gene1 in genes1:
                for gene2 in genes2:
                    expr1_gene = expr1.loc[gene1].values
                    expr2_gene = expr2.loc[gene2].values
                    if method == 'spearman':
                        corr, p = stats.spearmanr(expr1_gene, expr2_gene)
                    elif method == 'kendall':
                        corr, p = stats.kendalltau(expr1_gene, expr2_gene)
                    else:
                        raise ValueError(f"Unsupported method: {method}")
                    correlation_matrix.loc[gene1, gene2] = corr
                    pvalue_matrix.loc[gene1, gene2] = p
        self.coexpression_results = correlation_matrix
        self.pvalue_results = pvalue_matrix
        if output_file:
            self._save_results_to_tsv(output_file)
        return correlation_matrix, pvalue_matrix

    def _save_results_to_tsv(self, output_file: str) -> None:
        if self.coexpression_results is None or self.pvalue_results is None:
            raise ValueError("Please calculate the correlation matrix first")
        rows = []
        for gene1 in self.coexpression_results.index:
            for gene2 in self.coexpression_results.columns:
                corr = self.coexpression_results.loc[gene1, gene2]
                pval = self.pvalue_results.loc[gene1, gene2]
                rows.append({
                    'gene1': gene1,
                    'gene2': gene2,
                    'r': corr,
                    'p': pval
                })
        result_df = pd.DataFrame(rows)
        result_df.to_csv(output_file, sep='\t', na_rep='nan', index=False)
        print(f"Results saved to: {output_file}")

if __name__ == "__main__":
    analyzer = GeneCoexpressionAnalyzer.from_files(
        "output/CLR.ComBat.cis_gene.expression.matrix.tsv.gz", #cis gene expression matrix
        "output/CLR.ComBat.gene.expression.matrix.tsv.gz" #all gene expression matrix
    )
    analyzer.calculate_cross_matrix_correlation(
        method='spearman',
        output_file='output/spearman.coexpression.results.tsv'
    )
print('complete')
