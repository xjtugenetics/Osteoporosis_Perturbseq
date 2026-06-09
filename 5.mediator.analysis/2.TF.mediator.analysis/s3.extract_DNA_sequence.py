#python ~/Script/Extract-DNA-sequence.py xxx.bed
import re,sys,os
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
record=SeqIO.to_dict(SeqIO.parse("genome_hg19.fa","fasta"))
f1=open(sys.argv[1])
f2=open(sys.argv[1]+".sequence.fa","w")
for line in f1:
	lines=line.strip().split("\t")
	if line[0:3]!="chr":
		print("chr is missing")
	if line.strip()[-1]=="+":
		f2.write(">"+lines[3]+"\n")
		f2.write(str(record[lines[0]].seq[int(lines[1])-1:int(lines[2])])+"\n")
	elif line.strip()[-1]=="-":
		f2.write(">"+lines[3]+"\n")
		f2.write(str(Seq(str(record[lines[0]].seq[int(lines[1])-1:int(lines[2])])).reverse_complement())+"\n")
f1.close()
f2.close()
