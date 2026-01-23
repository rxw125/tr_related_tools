## step1 get yak files
trio_binning/bin/yak count -k31 -b37 -t10 -o assembly/pat.yak FJ0028_fa.hifi.fastq.gz
trio_binning/bin/yak count -k31 -b37 -t10 -o assembly/mat.yak FJ0028_mo.hifi.fastq.gz

## step2 assembly
hifiasm -o assembly/p1/FJ0028_p1 -t 24 -1 assembly/pat.yak -2 assembly/mat.yak FJ0028_p1.hifi.fastq.gz 

## step3 map 
minimap2 --MD -R '@RG\tID:foo\tSM:FJ0028_fa_p1' -ax map-hifi  -t 8 -Y assembly/p1/FJ0028_p1.dip.hap1.p_ctg.fa FJ0028_fa.hifi.fastq.gz -o Alignment/FJ0028_fa_p1/FJ0028_fa_p1.sam  
samtools view -hSb Alignment/FJ0028_fa_p1/FJ0028_fa_p1.sam -o Alignment/FJ0028_fa_p1/FJ0028_fa_p1.raw.bam 
rm -rf Alignment/FJ0028_fa_p1/FJ0028_fa_p1.sam

## step4 sort 
samtools sort -@ 4 -m 2G  -O bam -o Alignment/FJ0028_fa_p1/FJ0028_fa_p1.sort.bam Alignment/FJ0028_fa_p1/FJ0028_fa_p1.raw.bam
samtools index Alignment/FJ0028_fa_p1/FJ0028_fa_p1.raw.bam


## step5 snp calling longshot 
longshot --bam Alignment/FJ0028_fa_p1/FJ0028_fa_p1.sort.bam --ref assembly/p1/FJ0028_p1.dip.hap1.p_ctg.fa --out SNP_INDEL_Longshot/FJ0028_fa_p1/FJ0028_fa_p1.snp.vcf

## step5 snp calling Deepvarint(optional)
singularity exec --bind /annoroad/data:/annoroad/data  deepvariant_v1.2.0.sif /opt/deepvariant/bin/run_deepvariant --model_type=PACBIO --ref=assembly/p1/FJ0028_p1.dip.hap1.p_ctg.fa --reads=Alignment/FJ0028_fa_p1/FJ0028_fa_p1.sort.bam --output_vcf=SNP/FJ0028_fa_p1/FJ0028_fa_p1.vcf --output_gvcf=SNP/FJ0028_fa_p1/FJ0028_fa_p1.gvcf.gz --num_shards=20 --intermediate_results_dir SNP/FJ0028_fa_p1/tmp


## step6 whatshap
whatshap phase -o whatshap/FJ0028_fa_p1/FJ0028_fa_p1.phased.vcf --ignore-read-groups --tag=PS --reference=assembly/p1/FJ0028_p1.dip.hap1.p_ctg.fa SNP_INDEL_Longshot/FJ0028_fa_p1/FJ0028_fa_p1.snp.vcf Alignment/FJ0028_fa_p1/FJ0028_fa_p1.sort.bam

## step7 haptag
bgzip whatshap/FJ0028_fa_p1/FJ0028_fa_p1.phased.vcf &&\
tabix whatshap/FJ0028_fa_p1/FJ0028_fa_p1.phased.vcf.gz &&\
whatshap haplotag whatshap/FJ0028_fa_p1/FJ0028_fa_p1.phased.bam -r=assembly/p1/FJ0028_p1.dip.hap1.p_ctg.fa --output-haplotag-list whatshap/FJ0028_fa_p1/FJ0028_fa_p1.haplotag.list.xls --ignore-read-groups whatshap/FJ0028_fa_p1/FJ0028_fa_p1.phased.vcf.gz Alignment/FJ0028_fa_p1/FJ0028_fa_p1.sort.bam

## step8 check_haplotype
python3 script/get_PS.py -v FJ0028_fa_s1.phased.vcf.gz -o FJ0028_fa_s1.phased.stat
python3 script/update_haplotype.py -c FJ0028_fa_s1.phased.stat -r  FJ0028_fa_p1.haplotag.list.xls -o FJ0028_fa_p1.haplotag.list.update.xls
