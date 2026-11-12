#!/bin/bash
#SBATCH -J step37f
#SBATCH -p stajichlab -c 2 --mem 32G --time=6:00:00
#SBATCH --out /bigdata/stajichlab/lshad003/wf_protein_space/logs/step37f_abundance.%j.log
/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3 /bigdata/stajichlab/lshad003/wf_protein_space/scripts/step37f_abundance.py
rc=$?
echo "exit code $rc"
exit $rc
