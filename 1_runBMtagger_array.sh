#!/bin/bash

#use the current working directory and current modules
#$ -cwd -V
#orig 16G
#$ -b y -l mem_free=24G -P jravel-lab -q all.q -N hr_ct_clear -j y -o /local/scratch/kaylacarter2/logs/ -e /local/scratch/kaylacarter2/logs/

#settin-g the number of jobs to be executed
#$ -t 1-80

cd /local/scratch/kaylacarter2/ct_clear/00_raw

infile=`sed -n -e "$SGE_TASK_ID p" manifest_030424.lst`

raw_dir=/local/scratch/kaylacarter2/ct_clear/00_raw
human_genome_dir=/local/groupshare/ravel/mfrance/human_removal/source_hg38
out_dir=/local/projects-t3/LSVF/ct_clear/unzip_dump

zcat $raw_dir/source/${infile}.R1.fastq.gz > $out_dir/${infile}_1.fastq
zcat $raw_dir/source/${infile}.R2.fastq.gz > $out_dir/${infile}_2.fastq

bmtagger.sh -b $human_genome_dir/GRch38_p12.bitmask -x $human_genome_dir/GRch38_p12.srprism -T $out_dir -q 1 -1 $out_dir/${infile}_1.fastq -2 $out_dir/${infile}_2.fastq -o $raw_dir/human_removed/${infile}_taggedHuman.txt

/usr/local/packages/bbtools/filterbyname.sh in=$out_dir/${infile}_1.fastq out=$raw_dir/human_removed/${infile}_de_human_1.fastq names=$raw_dir/human_removed/${infile}_taggedHuman.txt include=f
/usr/local/packages/bbtools/filterbyname.sh in=$out_dir/${infile}_2.fastq out=$raw_dir/human_removed/${infile}_de_human_2.fastq names=$raw_dir/human_removed/${infile}_taggedHuman.txt include=f

echo $infile
wc -l $raw_dir/human_removed/${infile}_de_human_1.fastq

gzip ./human_removed/${infile}*

rm $out_dir/${infile}_1.fastq
rm $out_dir/${infile}_2.fastq
