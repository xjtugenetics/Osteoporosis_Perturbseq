#!/usr/bin/python3
#coding: utf-8
import argparse
import numpy as np
import scipy.stats as stats
import math
parser = argparse.ArgumentParser()
parser.add_argument('k', help='enter k')
parser.add_argument('file_path', help='enter file_path')
args = parser.parse_args()
k = args.k
url = args.file_path

def benjamini_hochberg_correction(p_values, alpha=0.05):
    p_values = np.asarray(p_values)
    n = len(p_values)
    sorted_idx = np.argsort(p_values)
    sorted_p = p_values[sorted_idx]
    ranks = np.arange(1, n + 1)
    critical_values = ranks * alpha / n
    valid_k = np.where(sorted_p <= critical_values)[0]
    if len(valid_k) == 0:
        threshold = 0
    else:
        threshold = sorted_p[valid_k[-1]]
    q_values = np.ones(n)
    for i in range(n):
        min_ratio = min([sorted_p[j] * n / (j + 1) for j in range(i, n)])
        q_values[sorted_idx[i]] = min(min_ratio, 1.0)
    return q_values

cluster = []
for i in range(int(k)):
    cluster.append(''.join(['c',str(i+1)]))
dic = dict.fromkeys(cluster,'NA')
print(dic)
pathway = []
for c in cluster:
    f = open('/'.join([url,'cluster',''.join(['r1.',c,'.txt.GOBP.significant.pathway.txt'])]),'r')
    lines = f.readlines()
    f.close()
    rl1 = []
    pvalue = []
    for line in lines:
        a = line.split('\n')[0].split('\t')
        if(a[0] != 'ID'):
            if(int(a[2].split('/')[0]) >= int(5)):
                rl1.append(line)
                pvalue.append(float(a[4]))
    fdr = benjamini_hochberg_correction(pvalue, alpha=0.05)
    rl2 = []
    for i in range(len(rl1)):
        a = rl1[i].split('\n')[0].split('\t')
        if(fdr[i] < float(0.05)):
            rl2.append('\t'.join([a[0],a[1],a[2],a[3],str(fdr[i]),a[6]]))
            pathway.append(a[1])
    dic[c] = '\t'.join(rl2)
    r1 = open('/'.join([url,'cluster',''.join(['r3.',c,'.txt.GOBP.significant.pathway.fdr0.05.txt'])]),'w')
    for l in rl2:
        r1.write(l+'\n')
    r1.close()
n1 = 0
n2 = 0
