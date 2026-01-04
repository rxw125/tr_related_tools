##step1 find-unique-kmers
trio_binning/bin/find-unique-kmers -k 19 -p 21 --path-to-kmc trio_binning/bin/kmc -o kmer21 -s tmp FJ0028_fa.hifi.fastq.gz FJ0028_mo.hifi.fastq.gz

##step2 classify-by-kmers
trio_binning/bin/classify-by-kmers FJ0028_s1.fastq.gz hapA_only_kmers.txt hapB_only_kmers.txt --haplotype-a-out-prefix FJ0028_s1_fa --haplotype-b-out-prefix FJ0028_s1_mo --unclassified-out-prefix FJ0028_s1_un --output_classfiy FJ0028_s1.classify.xls
