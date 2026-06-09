#!/usr/bin/python3
#coding: utf-8
import pandas as pd
from scipy.sparse import load_npz
import scanpy as sc

features = pd.read_csv("normalized_filtered_expression_matrix/features.tsv.gz",
                       sep="\t",
                       header=None,
                       names=["gene_id", "gene_name", "gene_type"],
                       dtype=str)
gene_id_map = features.groupby("gene_name")["gene_id"].apply(list).to_dict()
barcodes_df = pd.read_csv("normalized_filtered_expression_matrix/barcodes.tsv.gz",
                       sep="\t",
                       header=None)
barcodes = barcodes_df.iloc[:, 0].tolist()
matrix = sc.read_mtx("normalized_filtered_expression_matrix/matrix.mtx.gz")
matrix.var_names = barcodes
matrix.obs_names = features.set_index("gene_id").index

with open('gene.list.txt', "r") as f:
    target_genes = [line.strip() for line in f if line.strip()]

valid_genes = []
missing_genes = []
for gene in target_genes:
    if gene in gene_id_map:
        valid_genes.extend(gene_id_map[gene])
    else:
        missing_genes.append(gene)

matrix.obs = features.set_index("gene_id") 
adata_target = matrix[valid_genes, :].copy() 

expr_df = pd.DataFrame(adata_target.X.toarray(),
                       index=adata_target.obs["gene_name"], 
                       columns=adata_target.var_names)
expr_df.to_csv('output/CLR.ComBat.gene.expression.matrix.tsv',
               sep="\t",index_label="gene_name",
               na_rep="0")

print(f"Successfully extracted expression data for {len(valid_genes)} genes")
print(f"Expression matrix dimensions: {adata_target.shape} (genes × cells)")
if missing_genes:
    print(f"Missing genes: {missing_genes}")
print('complete')    
