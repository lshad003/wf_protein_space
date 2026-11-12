#!/bin/bash
#SBATCH -p stajichlab
#SBATCH -c 2
#SBATCH --mem 48G
#SBATCH --time 12:00:00
#SBATCH -J step37c
#SBATCH -o /bigdata/stajichlab/lshad003/wf_protein_space/logs/step37c_context.%j.log
/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3 /bigdata/stajichlab/lshad003/wf_protein_space/scripts/step37c_context.py
rc=$?
echo "exit code $rc"
exit $rc
