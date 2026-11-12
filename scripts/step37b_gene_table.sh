#!/bin/bash
#SBATCH -p epyc
#SBATCH -c 2
#SBATCH --mem 64G
#SBATCH --time 12:00:00
#SBATCH -J step37b
#SBATCH -o /bigdata/stajichlab/lshad003/wf_protein_space/logs/step37b_gene_table.%j.log
/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3 /bigdata/stajichlab/lshad003/wf_protein_space/scripts/step37b_gene_table.py
rc=$?
echo "exit code $rc"
exit $rc
