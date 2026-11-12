#!/bin/bash
#SBATCH -J step37e
#SBATCH -p stajichlab -c 2 --mem 32G --time=6:00:00
#SBATCH --out /bigdata/stajichlab/lshad003/wf_protein_space/logs/step37e_cluster_spread.%j.log
module load samtools
samtools --version | head -1
/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3 /bigdata/stajichlab/lshad003/wf_protein_space/scripts/step37e_cluster_spread.py
rc=$?
echo "exit code $rc"
exit $rc
