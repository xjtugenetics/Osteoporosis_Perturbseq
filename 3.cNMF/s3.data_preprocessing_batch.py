#!/usr/bin/python3
#coding: utf-8
import scanpy as sc
import pandas as pd
import os
data_path = 'filtered_expression_matrix'
output_path = 'cnmf_input_matrix.all.gene.batch.h5ad'

os.makedirs(os.path.dirname(output_path), exist_ok=True)
adata = sc.read_10x_mtx(data_path, var_names='gene_symbols', cache=True)  
print(f"Raw data: {adata.n_obs} cells, {adata.n_vars} genes")

sc.pp.filter_genes(adata, min_cells=10)    
print(f"After filtering: {adata.n_obs} cells, {adata.n_vars} genes")

barcodes = adata.obs.index.tolist()
sample_info = []
for barcode in barcodes:
    parts = barcode.split('-')
    if len(parts) > 1:
        sample_info.append(parts[1])
    else:
        sample_info.append('unknown')
adata.obs['sample'] = pd.Categorical(sample_info)
adata.write_h5ad(output_path)  

print(f"Processing complete, data saved to: {output_path}")
