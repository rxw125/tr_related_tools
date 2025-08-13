#! /usr/bin/env python3
import argparse
from asyncore import read
import sys
import os
import re
import collections
from tabnanny import verbose
from tracemalloc import start
import pysam
import numpy as np
from Bio import pairwise2
import editdistance

from datetime import datetime,date
from shutil import which
from seq2motif import get_motif
import scipy
from scipy.cluster.vq import vq,kmeans,whiten
from scipy import stats
import subprocess
from multiprocessing import Pool

bindir = os.path.abspath(os.path.dirname(__file__))

__author__='Liu Tao'
__mail__= 'taoliu@annoroad.com'

pat1=re.compile('^\s*$')

def parse_bed(bedfile:str , flank:int = 0) -> dict:
	r_list = []
	for line in bedfile: 
		if line.startswith('#') or re.search(pat1,line):continue
		tmp=line.rstrip().split('\t')
		r_list.append([tmp[0] , int(tmp[1]) , int(tmp[2]) , tmp[3], tmp[5]])
	return (r_list)

def sub_none(coordinates):

	'''
	Substitute None (soft-clipped/inserted) coordinates with a negative value
	'''
	return [-9999999 if v is None else v for v in coordinates]

def find_nearest(array, value):

	'''
	Find closest match in array, given value
	'''
	return (np.abs(array - value)).argmin()
def get_read_pos(mapda,start,end,flank,readlen):
	si=0
	ei=0
	start_cha=99999
	end_cha=99999
	for one in mapda:
		if one[1] :
			if abs(int(start)-int(one[1]))<start_cha:
				if one[0] or one[0] == 0:
					si=int(one[0])
				start_cha=abs(int(start)-int(one[1]))
			if abs(int(end)-int(one[1]))<end_cha:
				if one[0] or one[0] == 0:
					ei=int(one[0])
				end_cha=abs(int(end)-int(one[1]))
	if si >= flank:
		si=si-int(flank)
	else:
		si=0
	if readlen-ei >flank:
		ei=ei+flank
	else:
		ei=readlen-1
	return si,ei
def check_bam(bam):
	try:
		pysam.quickcheck(bam)
	except:
		now=datetime.now().strftime('%d/%m/%Y %H:%M:%S')
		print('[' + now + '][Errror] BAM ' + bam + ' does not exist, is not readable or is not a valid BAM')
		sys.exit(1)
	if not os.path.exists(bam + '.bai'):
		now=datetime.now().strftime('%d/%m/%Y %H:%M:%S')
		print('[' + now + '][Warning] Missing ' + bam + ' index. Creating')
	try:
		pysam.index(bam)
	except:
		now=datetime.now().strftime('%d/%m/%Y %H:%M:%S')
		print('[' + now + '][Errror] BAM ' + bam + ' could not be indexed')
		sys.exit(1)	

def caculate_copy_number1(inseq , unit):
	r=re.compile(unit)
	#count = len(r.findall(inseq))
	starts , ends = [] , []
	count = 0 
	for match in r.finditer(inseq):
		count += 1
		starts.append(match.start())
		ends.append(match.end())
	if count:
		return(count , min(starts) , max(ends))
	else:
		return( count , 'none' , 'none')

def get_similarity(score , start , end, unit_len ,  total_score , i1 ,i2 ):  ### tobechange
	Redit=editdistance.eval(i1[start:end],i2[start:end])
	#real_score = score - (unit_len - (end - start)) + Redit
	real_score = end -start - Redit
	#print(real_score , total_score)
	return(real_score/total_score)

def real_position(unit_len , i1 ,i2,start , end):
	diff = unit_len - (end - start)
	if diff :
		if i1.startswith('-'):
			r = re.compile('(^-+)')
			m = r.match(i1)
			dash_len = len(m.group(1))
			return(start-dash_len , end-dash_len)
		else:
			return(start , end )
	else:
		return(start , end )



def caculate_copy_number2(inseq , unit , cutoff , verbose):
	alignments = pairwise2.align.localms(inseq, unit , 1 , -1 , -100 ,-100)
	total_score =unit_len =  len(unit)
	region = []
	for i in alignments:
		i1, i2 , score , start , end = i
		#print(score)
		similarity = get_similarity(score , start , end , unit_len , total_score ,i1 ,i2 )
		real_start , real_end = real_position( unit_len , i1 , i2 , start , end )
		if similarity >= cutoff:
			region.append([real_start,real_end])
			if verbose:
				print(pairwise2.format_alignment(*i))
	if not len(region):
		return(0, 'none' , 'none')
	sorted_region = sorted(region , key=lambda a:a[0])
	#print(region , sorted_region)
	non_overlap_region = []
	non_overlap_region.append(sorted_region[0])
	for i,j in sorted_region[1:]:
		start , end = non_overlap_region[-1]
		if i >= end :
			non_overlap_region.append( [i,j] )
	if len(non_overlap_region):
		min_start = min([i[0] for i in non_overlap_region ])
		max_end = max([i[1] for i in non_overlap_region ])
		return(len(non_overlap_region), min_start , max_end)
	else:
		return( 0 , 'none' , 'none' )

# 互补序列方法1：用字典dictionary
def DNA_reverse_complement1(sequence):
	#构建互补字典
    comp_dict = {
        "A":"T",
        "T":"A",
        "G":"C",
        "C":"G",
        "a":"t",
        "t":"a",
        "g":"c",
        "c":"g",
    }
    #求互补序列
    #sequence_list = list(sequence)
    sequence_list = [comp_dict[base] for base in sequence]
    string = ''.join(sequence_list)
    return string[::-1]
def get_full_motif(motif):
	new_motifs=[]
	def moveid(seq):
		newseq=seq[1:]+seq[0]
		return newseq
	for one  in range(len(motif)):
		n=0
		finalseq=motif
		while n <= one:
			finalseq=moveid(finalseq)
			n+=1
		new_motifs.append(finalseq)
		revseq=DNA_reverse_complement1(finalseq)
		new_motifs.append(revseq)
	return new_motifs

def collect_motif_gt(type,each_reads_motif,ref_motif_copynumber,ref_motif,gt=2,ref_ratio=0.3,alt_ratio=0.8,depth=4):
	#type需要是STR或者VNTR，由于STR比较短和重复序列，所以需要对STR的序列进行处理，获得更多可能的motif,但是VNTR比较长，就不做处理。
	motif_copynumber=[float(ref_motif_copynumber)]
	#motif_reads=[]
	#print ("check2:",each_reads_motif)
	diff_motif_info={}
	other_motif_copyn=[]
	for one in each_reads_motif:
		each_reads_motifs=one.split("\t")
		if type == "STR":
			ref_motifs=get_full_motif(ref_motif)
			if each_reads_motifs[0] not in ref_motifs:   #motif\tmotif_len\tcopynumber
				if each_reads_motifs[0] not in diff_motif_info.keys():
					diff_motif_info[each_reads_motifs[0]]=0
				diff_motif_info[each_reads_motifs[0]]+=1
				other_motif_copyn.append(one)
				continue
			motif_copynumber.append(float(each_reads_motifs[2]))
		elif type == "VNTR":
			if each_reads_motifs[0] != ref_motif:
				if each_reads_motifs[0] not in diff_motif_info.keys():
					diff_motif_info[each_reads_motifs[0]]=0
				diff_motif_info[each_reads_motifs[0]]+=1
				other_motif_copyn.append(one)
				continue
			motif_copynumber.append(float(each_reads_motifs[2]))

	#	motif_reads.append(each_reads_motifs[0])
	#print ("check5:whiten",motif_copynumber)
	diff_motif_gt=""
	for key in diff_motif_info.keys():
		diff_motif_gt+="{0}({1}),".format(key,diff_motif_info[key])
	if len(motif_copynumber)<=depth:
		motif_copynumber=motif_copynumber[1:]
		cp_readnum={}
		for one in motif_copynumber:
			if one not in cp_readnum.keys():
				cp_readnum[one]=0
			cp_readnum[one]+=1
		cp_readnum_str=""
		for one in cp_readnum.keys():
			one_num=cp_readnum[one]
			cp_readnum_str+="{0}({1}),".format(one,one_num)
		final_info="./.:{0}".format(motif_copynumber) #ref类型motif的copy数目，非ref的motif及其copy数目
		return final_info,cp_readnum_str,diff_motif_gt
	try:
		data=whiten(motif_copynumber)
	except TypeError:
		data=motif_copynumber
#	data=whiten(motif_copynumber)
#	print ("motif_copynumber:",motif_copynumber)
	centroid=kmeans(data,gt)[0]
	#print ("check4:qv:",data,centroid)
	label=vq(data,centroid)[0]
#	print ("check_label",label)
	label_ref=[]
	label_alt=[]
	ref_label=0
	for n in range(len(label)):
		if n==0:
			ref_label=label[n]
		else:
			if label[n]==ref_label:
				label_ref.append(motif_copynumber[n])
			else:
				label_alt.append(motif_copynumber[n])
	GT="0/0"
#	print ("checkvlue:",data,label_ref,label_alt)
	if len(label_ref)==0:
		GT="1/1"
	elif len(label_alt)==0:
		GT="0/0"
	else:
	#方差齐致性检验
		if len(label_ref)<3 and len(label_alt)<3:
	#		print ("check1:",label_ref,label_alt)
			GT="./."
		else:
	#		print ("check6:",label_ref,label_alt)
			if len(label_ref) != len(label_alt):
				pvalue=stats.ttest_ind(label_ref,label_alt)[1]
	#			print ("check7:",pvalue)
			else:
				dev=stats.levene(label_ref,label_alt)[1]
	#			print ("check7:dev ",dev)
				type="True"
				if dev >0.05:
					type="True"
				else:
					type="False"
				pvalue=stats.ttest_ind(label_ref,label_alt,equal_var=type)[1]
	#			print ("check9:",pvalue)
			if pvalue>0.05:
				GT="0/0"
				label_ref+=label_alt
				label_alt=[]
			else:
				one_alt_ratio=float(len(label_alt))/(float(len(label_ref))+float(len(label_alt)))
				if one_alt_ratio < ref_ratio:
					GT="0/0"
				elif one_alt_ratio <alt_ratio:
					GT="0/1"
				else:
					GT="1/1"
	ref_motif_reads_number=alt_motif_reads_number=refmotif_copy_n=altmotif_copy_n=0
	all_motif_copy_number={}
#	print ("GT:",GT,label_ref,label_alt)
	for onec in label_ref:
		ref_motif_reads_number+=1
		if onec not in all_motif_copy_number.keys():
			all_motif_copy_number[onec]=0
		all_motif_copy_number[onec]+=1
	for twoc in label_alt:
		alt_motif_reads_number+=1
		if twoc not in all_motif_copy_number.keys():
			all_motif_copy_number[twoc]=0
		all_motif_copy_number[twoc]+=1
	#motif的copy数目用不同方法替代，mean，
	if len(label_ref)>0:
#		print ("label_ref:",label_ref)
		refmotif_copy_n=round(np.mean(label_ref),1)
#		print ("dda\n")
	else:
		refmotif_copy_n=0
#		print ("ddb\n")
#	print ("check10:",refmotif_copy_n)
	if len(label_alt)>0:
		altmotif_copy_n=round(np.mean(label_alt),1)
#		print ("ddc\n")		
	else:
		altmotif_copy_n=0
#		print ("dde\n")
#	print ("check11:",altmotif_copy_n)
	genome_type="{0}:{1}/{2}:{3}/{4}".format(GT,refmotif_copy_n,altmotif_copy_n,ref_motif_reads_number,alt_motif_reads_number)
#	print ("check12:\n")
	modif_copy_reads_number=""
	for one_motif_CN in all_motif_copy_number.keys():
		values=all_motif_copy_number[one_motif_CN]
		modif_copy_reads_number+="{0}({1}),".format(one_motif_CN,values)
#	print ("check13:",modif_copy_reads_number)
	diff_motif=0
	for value in diff_motif_info.values():
		diff_motif+=value
#	print ("check14:\n")
	if diff_motif >0:
		modif_copy_reads_number+="0({0})".format(diff_motif)
#	print ("check15:\n")
#	print ("check16:",genome_type,modif_copy_reads_number,diff_motif_gt)
	return genome_type,modif_copy_reads_number,diff_motif_gt



def extract_seq_and_copy_number(type,bamfile , chr , start ,end, unit ,verbose, tmpdir,ref_motif_cp_num,flank,genomefa):
	copy_number = []
	starts = []
	ends = []
	each_reads_motif=[]
	if start >= flank:
		start = start-flank
	else:
		start =0
	fa=pysam.FastaFile(genomefa)
	chrlen=len(fa.fetch(chr))
	if end+flank>=chrlen:
		end=chrlen
	else:
		end=end+flank
	for read in bamfile.fetch(chr,start,end):
		if not read.is_unmapped and not read.is_secondary and not read.is_supplementary:
				read_start=read.reference_start
				read_end=read.reference_end

				if read_start <= start and read_end >= end:
					sequence=read.query_sequence #changed seq with query sequence
					coord=np.asarray(sub_none(read.get_reference_positions(full_length=True)))
					#s_,e_=min(coord, key=lambda x:abs(x-start)), min(coord, key=lambda x:abs(x-end)) 
					#s_i,e_i = [i for i,e in enumerate(coord) if e == s_][0], [i for i,e in enumerate(coord) if e == e_][0]
					#finalseq=sequence[s_i:e_i+1]
				
					mapda=read.get_aligned_pairs(matches_only=False, with_seq=True)
					readlen=len(sequence)
					si , ei=get_read_pos(mapda,start,end,0,readlen)
					sio , eio=find_nearest(coord,start),find_nearest(coord,end)
#					print ("new:",si,ei,"old:",sio,eio)
				#	for testone in mapda:
				#		print(testone)
					#print("\n".join(list(mapda)))
#					print ("==="*20)
					#if read.is_reverse:
					#	sequence = DNA_reverse_complement1(sequence)
					finalseq = sequence[si:ei].upper()
#					print (">readid\n"+finalseq+"\n")
					read_motif=get_motif(finalseq,tmpdir,unit) #motif\tmotif_len\tcopynumber
#					print("read_motif:",read_motif)
					each_reads_motif.append(read_motif)
#					a_copy_number = 0
#					if len(unit) < 10 :
#						a_copy_number , st , ed = caculate_copy_number1(finalseq , unit)
#					else:
#						#print(caculate_copy_number2(finalseq , unit , cutoff ,verbose))
#						a_copy_number , st , ed= caculate_copy_number2(finalseq , unit , cutoff ,verbose)
#					copy_number.append(a_copy_number)
#					if st != 'none': 
#						starts.append(coord[si] + st)
#						ends.append(coord[si] + ed)
#					if verbose:
#						print(read.query_name , read.is_reverse, si,ei,a_copy_number , st , ed)
					#if a_copy_number > 0 :
					#	print(read.query_sequence)
	#print(copy_number , starts, ends)
#	print ("collect_motif_gt in:",each_reads_motif,ref_motif_cp_num,unit)
	genome_type,modif_copy_reads_number,diff_motif=collect_motif_gt(type,each_reads_motif,ref_motif_cp_num,unit)
#	print ("return:",genome_type,modif_copy_reads_number,diff_motif)
	return genome_type,modif_copy_reads_number,diff_motif

def main():
	parser=argparse.ArgumentParser(description=__doc__,
			formatter_class=argparse.RawDescriptionHelpFormatter,
			epilog='author:\t{0}\nmail:\t{1}'.format(__author__,__mail__))
	parser.add_argument('-b','--bed',help='input bed file',dest='bed',type=open,required=True)
	parser.add_argument('-r','--ref',help='input ref file',dest='ref',required=True)
	parser.add_argument('-bam','--bam',help='input bam file',dest='bam',nargs='+',required=True)
	parser.add_argument('-n','--name',help='input name list',dest='name',nargs='+',required=True)
	parser.add_argument('-o','--output',help='output file',dest='output',type=argparse.FileType('w'),required=True)
	parser.add_argument('-f','--flank',help='flank length',dest='flank',type=int,default=0)
	parser.add_argument('-v','--verbose',help='output alignment information',dest='verbose',action='store_true')
	parser.add_argument('-t','--tmp',help='input dirname keep tmp files',dest='tmp',required=True)
	parser.add_argument('-type','--type',help='input type:STR or VNTR',dest='type',required=True)
	args=parser.parse_args()
	tmpdir = os.path.join(args.tmp,"tmp")
	bedfile = parse_bed(args.bed)
	args.output.write('chr\tstart\tend\tunit\tunit_copy_number\t{0}\n'.format('\t'.join(args.name)))
	r_dict = collections.OrderedDict()
	for name , a_bam in zip(args.name , args.bam):
#		print('check ' , a_bam , name)
		#check_bam(a_bam)
		bamfile=pysam.AlignmentFile(a_bam,'rb')
		for a_bed in bedfile:
			chr = a_bed[0]
			start = a_bed[1] 
			end = a_bed[2]
			unit = a_bed[3].upper()
			unit_cpnumber = float(a_bed[4])
			out = '{0}\t{1}\t{2}\t{3}\t{4}'.format(chr , start ,end , unit, unit_cpnumber)
			if args.verbose:
				print('--------------',out)
			if out not in r_dict:
				r_dict[out] = {}
			genome_type,modif_copy_reads_number,diff_motif = extract_seq_and_copy_number(args.type,bamfile, chr, start, end, unit ,  args.verbose , tmpdir,unit_cpnumber,args.flank,args.ref)
			#type,bamfile , chr , start ,end, unit , cutoff , verbose ,tmpdir,ref_motif_cp_num,flank
			#copy, starts , ends = extract_seq_and_copy_number(bamfile, chr, start, end, unit , args.similarity , args.verbose)
			r_dict[out][name] =genome_type+"|"+modif_copy_reads_number+"|"+diff_motif
		#	copy_number = list(map(str , copy))
		#	if len(copy_number):
		#		tt = collections.Counter(copy_number)
		#		for i in tt:
		#			if not name in r_dict[out]:
		#				r_dict[out][name] = '{0}({1})'.format(i , tt[i])
		#			else:
		#				r_dict[out][name] += ',{0}({1})'.format(i , tt[i])
		#		if len(starts):
		#			r_dict[out][name] +="|{0}-{1}".format(min(starts),max(ends))
		#		else:
		#			pass
		#			#r_dict[out][name] +="|none-none"
		#	else:
		#		r_dict[out][name] = '-'
				#r_dict[out][name] +="-{1}".format(min_start,max_end)
		bamfile.close()
	#print(r_dict)
	#bedfile = read_bed(args.bed)
#	with open(args.bed,'r') as con:
#	print ("final:")
	for line in bedfile:
#		print ("check18:",line)
		#if line.startswith("#") or not len(line.strip()):
		#	continue
		#lines=line.strip().split("\t")
		lines=line
		#key="{0}\t{1}\t{2}\t{3}\t{4}".format(lines[0],lines[1],lines[2],lines[3],lines[5])
		key="{0}\t{1}\t{2}\t{3}\t{4}".format(lines[0],lines[1],lines[2],lines[3],float(lines[4]))
		final_con=key
#		print ("check17:",key)
		for one_sample in args.name:
			values=r_dict[key][one_sample]
			final_con+="\t"+values
#		print ("final2:",final_con)
		args.output.write(final_con+"\n")

if __name__ == '__main__':
	main()
