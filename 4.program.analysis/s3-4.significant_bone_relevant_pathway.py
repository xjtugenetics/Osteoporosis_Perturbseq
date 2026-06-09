#!/usr/bin/python3
#coding: utf-8
import argparse
parser = argparse.ArgumentParser()
parser.add_argument('k_num', help='enter k_num')
parser.add_argument('bone_pathway_file', help='enter bone_pathway_file')
parser.add_argument('file_path', help='enter file_path')
args = parser.parse_args()
bone_pathway_file = args.bone_pathway_file
k_num = args.k_num
url = args.file_path

f1 = open(bone_pathway_file,'r')
lines = f1.readlines()
f1.close()
key_pathway = []
for line in lines:
    a = line.split('\n')[0]
    key_pathway.append(a)
rl = []
for i in range(int(k_num)):
    f2 = open(''.join([url,'/cluster/',''.join(['r3.c',str(i+1),'.txt.GOBP.significant.pathway.fdr0.05.txt'])]),'r')
    lines = f2.readlines()
    f2.close()
    for line in lines:
        a = line.split('\n')[0].split('\t')
        if(a[0] != 'ID'):
            if a[1] in key_pathway:
                rl.append('\t'.join([''.join(['c',str(i+1)]),a[0],a[1],a[2],a[3],a[4],a[5]]))
r = open(''.join([url,'/r4.cluster.significant.bone.pathway.summary.txt']),'w')
r.write('\t'.join(['Program','ID','Description','GeneRatio','BgRatio','p.adjust','geneID'])+'\n')
for l in rl:
    r.write(l+'\n')
r.close()
