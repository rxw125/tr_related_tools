#!/usr/bin/env python3
"""
do something
"""
import argparse
import os
import sys
import re
import logging
bin = os.path.abspath(os.path.dirname(__file__))



def read_chr(chr):
	chr_ps={}	
	with open(chr,"r") as file:
		for line in file:
			line=line.rstrip()
			tmp=line.split("\t")
			if not tmp[0] in chr_ps:
				chr_ps[tmp[0]]={}
				chr_ps[tmp[0]][tmp[1]]=tmp[2]
			else:
				chr_ps[tmp[0]][tmp[1]]=tmp[2]
	return chr_ps

def update_read(chr_ps,read,out):
	with open(read,"r") as file, open(out,"w") as outfile:
		for line in file:
			line=line.rstrip()
			if line.startswith("#"):
				outfile.write(line+"\n")
				continue
			tmp=line.split("\t")
			if tmp[3] in chr_ps:
				if tmp[2] in chr_ps[tmp[3]]:
					db_tag = chr_ps[tmp[3]][tmp[2]]
					if db_tag == "H2":
						if tmp[1] == "H1":
							tmp[1] = "H2"
						elif tmp[1] == "H2":
							tmp[1] = "H1"
					elif db_tag == "none":
						tmp[1]="none"
			outfile.write("\t".join(tmp)+"\n")


def main():
	parser=argparse.ArgumentParser()
	parser.add_argument('-o','--outfile',help='outfile name',dest='outfile',type=str,required=True)
	parser.add_argument('-r','--read',help='read hap name',dest='read',type=str,required=True)
	parser.add_argument('-c','--chr',help='chr ps  name',dest='chr',type=str,required=True)
	args=parser.parse_args()
	chr_ps = read_chr(args.chr)
	read_ps = update_read(chr_ps,args.read,args.outfile)


if __name__=="__main__":
	main()
