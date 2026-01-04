#!/usr/bin/env python3
import sys
import os
import gzip
from collections import defaultdict
import argparse

def parse_vcf(vcf_file):
    """
    解析VCF文件，统计每条染色体每个PS值的GT信息
    """
    stats = defaultdict(lambda: defaultdict(lambda: {"0|1": 0, "1|0": 0}))
    
    # 打开文件（支持gzip压缩文件）
    if vcf_file.endswith('.gz'):
        f = gzip.open(vcf_file, 'rt')
    else:
        f = open(vcf_file, 'r')
    
    with f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.strip().split('\t')
            chrom = fields[0]
            format_fields = fields[8].split(':')
            sample_fields = fields[9].split(':')
            format_dict = {fmt: idx for idx, fmt in enumerate(format_fields)}
            
            gt_idx = format_dict.get('GT')
            ps_idx = format_dict.get('PS')
            if gt_idx is None or ps_idx is None:
                continue
            gt = sample_fields[gt_idx]
            ps = sample_fields[ps_idx]
            
            if gt!="0|1" and gt !="1|0":
                continue
            if ps == '.':
                continue
            
            # 统计GT为0|1或1|0的位点
            if gt == '0|1':
                stats[chrom][ps]["0|1"] += 1
            elif gt == '1|0':
                stats[chrom][ps]["1|0"] += 1
    
    return stats

def determine_group(count_01, count_10):
    """
    根据0|1和1|0的数量确定group
    """
    if count_01 > count_10:
        return "H1"
    elif count_01 < count_10:
        return "H2"
    else:
        return "none"

def write_output(stats, output_file):
    with open(output_file, 'w') as f:
        f.write("CHROM\tPS\tGROUP\tCOUNT_0|1\tCOUNT_1|0\n")
        sorted_chroms = sorted(stats.keys(), 
                              key=lambda x: (int(x[3:]) if x.startswith('chr') and x[3:].isdigit() else float('inf'), x))
        for chrom in sorted_chroms:
            sorted_ps = sorted(stats[chrom].keys(), 
                              key=lambda x: int(x) if x.isdigit() else float('inf'))
            for ps in sorted_ps:
                count_01 = stats[chrom][ps]["0|1"]
                count_10 = stats[chrom][ps]["1|0"]
                group = determine_group(count_01, count_10)
                f.write(f"{chrom}\t{ps}\t{group}\t{count_01}\t{count_10}\n")

def main():
    parser = argparse.ArgumentParser(description='统计VCF文件中每条染色体每个PS值的GT信息')
    parser.add_argument('-v','--vcf_file', help='输入VCF文件（支持.gz压缩格式）',dest='vcf',type=str,required=True)
    parser.add_argument('-o', '--output', default='ps_gt_stat.txt', help='输出文件路径（默认: ps_gt_stats.txt）')
    
    args = parser.parse_args()
    
    # 检查输入文件是否存在
    if not os.path.exists(args.vcf):
        print(f"错误: 输入文件 '{args.vcf}' 不存在！")
        sys.exit(1)
    
    print(f"正在解析VCF文件: {args.vcf}")
    stats = parse_vcf(args.vcf)
    
    print(f"正在写入结果到: {args.output}")
    write_output(stats, args.output)
    
    # 打印统计摘要
    total_chroms = len(stats)
    total_ps = sum(len(ps_dict) for ps_dict in stats.values())
    
    print(f"统计完成！")
    print(f"  处理的染色体数: {total_chroms}")
    print(f"  统计的PS值总数: {total_ps}")
    print(f"  结果已保存到: {args.output}")

if __name__ == "__main__":
    main()
