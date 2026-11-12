#!/bin/bash
#SBATCH -J step37d
#SBATCH -p stajichlab -c 16 --mem 96G --time=2-00:00:00
#SBATCH --out /bigdata/stajichlab/lshad003/wf_protein_space/logs/step37d_genomad.%j.log
# Step 37d: geNomad 1.12.0 end-to-end (database v1.9, default settings) on contigs with >= 10 EU genes and
# length-matched contigs with 1 EU gene; CheckV 1.0.1 (database v1.2) on the virus calls; summary.
W=/bigdata/stajichlab/lshad003/wf_protein_space
PY=/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
D=$W/results/step37d
GDB=/srv/projects/db/genomad/1.9/genomad_db
export PATH=/bigdata/stajichlab/lshad003/condaenvs/genomad/bin:$PATH
hostname; date
$PY $W/scripts/step37d_prep.py || { echo "exit 1 (prep)"; exit 1; }
genomad --version
genomad end-to-end --splits 8 -t 16 $D/step37d_contigs.fna $D/genomad $GDB || { echo "exit 1 (genomad)"; exit 1; }
V=$D/genomad/step37d_contigs_summary/step37d_contigs_virus.fna
if [ -s $V ]; then
  module load checkv/1.0.1
  echo "CHECKVDB $CHECKVDB"
  checkv end_to_end $V $D/checkv -t 16 -d $CHECKVDB || echo "checkv failed; summary runs without it"
else
  echo "no virus calls; CheckV skipped"
fi
$PY $W/scripts/step37d_summary.py || { echo "exit 1 (summary)"; exit 1; }
date
echo "exit code 0"
