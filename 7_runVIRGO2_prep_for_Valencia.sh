#!/bin/bash

#job information
#SBATCH -J virgo2_convert

#job configuration
#SBATCH -D /local/scratch/kaylacarter2/ct_clear/02_virgo/ --export=ALL

#resources
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=128G

#logging
#SBATCH --output="/local/scratch/kaylacarter2/logs/virgo2_convert_%j.out" --error="/local/scratch/kaylacarter2/logs/virgo2_convert_%j.err"



cd /local/scratch/kaylacarter2/ct_clear/02_virgo/

pwd

/usr/local/packages/python-3.8.2/bin/python3.8 /local/scratch/kaylacarter2/ct_clear/02_virgo/VIRGO2convertCST.py ra_042125.csv



