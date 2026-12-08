#!/bin/bash

#job information
#SBATCH -J virgo2_compile

#job configuration
#SBATCH -D /local/scratch/kaylacarter2/ct_clear/02_virgo/ --export=ALL

#resources
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=64G

#logging
#SBATCH --output="/local/scratch/kaylacarter2/logs/virgo2_compile_%A_%a.out" --error="/local/scratch/kaylacarter2/logs/virgo2_compile_%A_%a.err"



cd /local/scratch/kaylacarter2/ct_clear/02_virgo

pwd

/usr/local/packages/python-3.8.2/bin/python3.8 ./VIRGO2.py compile -i /local/scratch/kaylacarter2/ct_clear/02_virgo/mapping_out/ -o /local/scratch/kaylacarter2/ct_clear/02_virgo/compiled
