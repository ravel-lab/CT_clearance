#!/bin/bash

#job information
#SBATCH -J ct_clear_VIRGO2

#job configuration
#SBATCH -D /local/scratch/kaylacarter2/ct_clear/02_virgo/ --export=ALL

#resources
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=8 --mem=250G --array=1-1076

#logging
#SBATCH --output="/local/scratch/kaylacarter2/logs/ct_clear_virgo2_%A_%a.out" --error="/local/scratch/kaylacarter2/logs/ct_clear_virgo2_%A_%a.err"



cd /local/scratch/kaylacarter2/ct_clear/02_virgo/

infile=$(sed -n "${SLURM_ARRAY_TASK_ID}p"  manifest_031325.lst)

echo $infile

/usr/local/packages/python-3.8.2/bin/python3.8 VIRGO2.py map -r /local/projects-t3/LSVF/LSVF_Metagenomes/01_QC_Processed_Reads/${infile}_pe_se.fq.gz  -c 1 -p 8 --outputPrefix /local/scratch/kaylacarter2/ct_clear/02_virgo/${infile}
