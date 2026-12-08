#!/bin/bash

#job information
#SBATCH -J virgo2_ra

#job configuration
#SBATCH -D /local/scratch/kaylacarter2/ct_clear/02_virgo/ --export=ALL

#resources
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=96G

#logging
#SBATCH --output="/local/scratch/kaylacarter2/logs/virgo2_ra_%A_%a.out" --error="/local/scratch/kaylacarter2/logs/virgo2_ra_%A_%a.err"



cd /local/scratch/kaylacarter2/ct_clear/02_virgo/

/usr/local/packages/python-3.8.2/bin/python3.8 VIRGO2_calc_species_comp_glcorr.py length_NR_Taxa_031725_decontam_removed_MG2512_0715_8_042125.csv ra_042125.csv
