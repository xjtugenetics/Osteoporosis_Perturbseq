#python ~/Script/Extract-DNA-sequence.py xxx.bed cluster.genes
import re,sys,os
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils import GC
record=SeqIO.to_dict(SeqIO.parse("genome_hg19.fa","fasta"))
f1=open(sys.argv[1])
w1={} #promoter:GC
for line in f1:
	lines=line.strip().split("\t")
	if line[0:3]!="chr":
		print("chr is missing")
	w1[lines[3]]=str(GC(str(record[lines[0]].seq[int(lines[1])-1:int(lines[2])])))
f1.close()

f2=open("GSE151322_rep12.genes.expression.mean")
w3={} #promoter:expression
for line in f2:
	lines=line.strip().split("\t")
	w3[re.sub("\.[0-9][0-9]*$","",lines[0])]=lines[1]
f2.close()

f3=open(sys.argv[2])
w4={} #cluster.genes
for line in f3:
	w4[line.strip()]=""
f3.close()

f4=open(sys.argv[2]+".control.genes.GC.expression","w")
f4.write("gene_id\tgroup\tGC\texpression\n")
for gene1 in w1:
	gene=re.sub("\.[0-9][0-9]*;.*$","",gene1)
	if gene in w3:
		if gene in w4:
			f4.write(gene+"\ttarget\t"+w1[gene1]+"\t"+w3[gene]+"\n")
		else:
			f4.write(gene+"\tcontrol\t"+w1[gene1]+"\t"+w3[gene]+"\n")
f3.close()
f4.close()
