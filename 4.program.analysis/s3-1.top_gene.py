#!/usr/bin/python3
#coding: utf-8
import os
import gzip
import argparse
parser = argparse.ArgumentParser()
parser.add_argument('file_name', help='enter your file_name')
parser.add_argument('file_gene_name', help='enter your file_gene_name')
parser.add_argument('output_path', help='enter output_path')
args = parser.parse_args()
gene_zscore_file = args.file_name
hvg_gene_file = args.file_gene_name
folder_name = args.output_path

if not os.path.exists(folder_name):
    try:
        os.makedirs(folder_name, mode=0o755)
        print(f"Successfully created folder: {folder_name}")
    except OSError as e:
        print(f"Failed to create folder: {e}")
else:
    print(f"Folder already exists: {folder_name}")

f1 = open(gene_zscore_file, 'r')
lines = f1.readlines()
rl = []
for i in range(len(lines)):
    if(i != 0):
        geneid = []
        zscore = []
        a = lines[0].split()
        b = lines[i].split()
        for j in range(len(b)):
            if(j != 0):
                geneid.append(a[j-1].split('.')[0])
                zscore.append(float(b[j]))
        dic1 = dict(zip(geneid,zscore))
        sorted_items = sorted(dic1.items(), key=lambda item: item[1], reverse=True)
        top_keys = [item[0] for item in sorted_items[:300]]
        r = open('/'.join([folder_name,''.join(['r1.c',str(b[0]),'.txt'])]),'w')
        for k in top_keys:
            r.write(k+'\n')
        r.close()
print('complete')
