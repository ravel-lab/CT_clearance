#!/bin/bash

#use the current working directory and current modules
#$ -cwd -V

#$ -b y -l mem_free=96G -P jravel-lab -q threaded.q -pe thread 4 -N ct_clear_pre -j y -o /local/scratch/kaylacarter2/logs/ -e /local/scratch/kaylacarter2/logs/

#setting the number of jobs to be executed
#$ -t 1-7

cd /local/scratch/kaylacarter2/ct_clear/01_preprocess

infile=`sed -n "$SGE_TASK_ID p" manifest_UNPROCESSED_031224.lst`

./preprocessV3.sh $infile

echo $infile
