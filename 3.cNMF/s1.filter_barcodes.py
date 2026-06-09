#!/usr/bin/python3
#coding: utf-8
import math
import gzip
import numpy as np
barcode = []
with gzip.open('/example.data/feature_matrix/barcodes.tsv.gz','rt') as f1:
    lines = f1.readlines()
for line in lines:
    a = line.split()
    barcode.append(a[0])
f2 = open('/example.data/covariate.matrix','r')
lines = f2.readlines()
f2.close()
l1 = []
n1 = []
n2 = []
l2 = []
for line in lines:
    a = line.split()
    if(a[0] != '(Intercept)'):
        l1.append('\t'.join([a[2],a[3],a[6]]))
        l2.append(line)
        n1.append(float(a[2]))
        n2.append(float(a[3]))
dic = dict(zip(barcode,l1))
rl = []
b1 = np.quantile(n1, 0.01)
b2 = np.quantile(n1, 0.99)
c1 = np.quantile(n2, 0.01)
c2 = np.quantile(n2, 0.99)
for k in dic.keys():
    a = dic[k].split()
    if b1 >= float(a[0]) or float(a[0]) >= b2 or c1 >= float(a[1]) or float(a[1]) >= c2 or float(a[2]) >= 0.1:
        rl.append(k)
r1 = open('r1.filtered.removed.barcodes.txt','w')
for l in rl:
    r1.write(l+'\n')
r1.close()
dic2 = dict(zip(barcode,l2))
r2 = open('r1.filtered.barcodes.covariate.matrix','w')
r2.write('\t'.join(['barcode',lines[0]]))
for k in dic.keys():
    a = dic2[k].split()
    if b1 < float(a[2]) and float(a[2]) < b2 and c1 < float(a[3]) and float(a[3]) < c2 and float(a[6]) < 0.1:
        r2.write('\t'.join([k,dic2[k]]))
r2.close()
