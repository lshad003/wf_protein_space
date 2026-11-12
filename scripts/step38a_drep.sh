#!/bin/bash
#SBATCH -J step38a
#SBATCH -p stajichlab -c 16 --mem 64G --time=2-00:00:00
#SBATCH --out /bigdata/stajichlab/lshad003/wf_protein_space/logs/step38a_drep.%j.log
# Step 38a: one dRep run on the pooled WF22/WF23/WF24 deposit MAGs; species clusters at 95% ANI (-sa 0.95),
# 30% alignment coverage (-nc 0.30), completeness >= 50 and contamination <= 10 from the deposit tables.
W=/bigdata/stajichlab/lshad003/wf_protein_space
PY=/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
D=$W/results/step38
if [ -e $D/drep ]; then echo "REFUSING: $D/drep exists"; exit 1; fi
hostname; date
$PY $W/scripts/step38a_prep.py || { echo "exit 1 (prep)"; exit 1; }
export PATH=/bigdata/stajichlab/lshad003/condaenvs/drep/bin:$PATH
dRep -h 2>&1 | head -3
dRep dereplicate $D/drep -g $D/genome_list.txt --genomeInfo $D/genome_info.csv -comp 50 -con 10 -sa 0.95 -nc 0.30 -p 16 \
  || { echo "exit 1 (dRep)"; exit 1; }
$PY $W/scripts/step38a_summary.py || { echo "exit 1 (summary)"; exit 1; }
date
echo "exit code 0"
