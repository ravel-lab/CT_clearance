#!/bin/bash

#job information
#SBATCH -J virgo2_add

#job configuration
#SBATCH -D /local/scratch/kaylacarter2/ct_clear/02_virgo/ --export=ALL

#resources
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=64G

#logging
#SBATCH --output="/local/scratch/kaylacarter2/logs/virgo2_add_%A_%a.out" --error="/local/scratch/kaylacarter2/logs/virgo2_add_%A_%a.err"



cd /local/scratch/kaylacarter2/ct_clear/02_virgo

pwd

/usr/local/packages/python-3.8.2/bin/python3.8 VIRGO2_add_length_taxa.py compiled.summary.NR_031725.txt length
