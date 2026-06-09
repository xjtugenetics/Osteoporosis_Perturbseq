#!/usr/bin/python3
#coding: utf-8
import os
import pandas as pd
import numpy as np
from scipy.io import mmread
import scipy.sparse as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import scanpy as sc
from cnmf import cNMF, Preprocess
import seaborn as sns

if not os.path.exists('epromoter/output/batch'):
    os.mkdir('epromoter/output/batch')
    
np.random.seed(14)
adata = sc.read('cnmf_input_matrix_all_gene_batch.h5ad')
p = Preprocess(random_seed=14)
(adata_c, adata_tpm, hvgs) = p.preprocess_for_cnmf(adata, harmony_vars=['sample'], n_top_rna_genes = 6000, librarysize_targetsum= 1e6,save_output_base='cNMF_output/batch/batchcorrect')

cnmf_obj_corrected = cNMF(output_dir='cNMF_output/batch', name='batchcorrect')
print('complete_correct')
cnmf_obj_corrected.prepare(counts_fn='cNMF_output/batch/batchcorrect.Corrected.HVG.Varnorm.h5ad',
                           tpm_fn='cNMF_output/batch/batchcorrect.TP10K.h5ad',
                           genes_file='cNMF_output/batch/batchcorrect.Corrected.HVGs.txt',
                           components = np.arange(15, 70, 5), n_iter=100, seed=14, num_highvar_genes=6000)
print('complete_prepare')
cnmf_obj_corrected.factorize(worker_i=0, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=1, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=2, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=3, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=4, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=5, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=6, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=7, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=8, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=9, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=10, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=11, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=12, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=13, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=14, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=15, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=16, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=17, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=18, total_workers=20)
cnmf_obj_corrected.factorize(worker_i=19, total_workers=20)
print('complete_factorize')
cnmf_obj_corrected.combine()
print('complete_combine')
cnmf_obj_corrected.consensus(k=25, density_threshold=2, show_clustering=True, close_clustergram_fig=False)
print('complete_consensus')
print('complete_all')
