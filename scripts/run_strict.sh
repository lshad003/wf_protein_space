#!/bin/bash
#SBATCH -p stajichlab -c 2 --mem 64G --time=1-00:00:00
#SBATCH --out /bigdata/stajichlab/lshad003/wf_protein_space/logs/%x.%j.log
# Runs the strict-universe chains: 41 (41a-41d), 40 (40a, 40b) or 42 (42a). Usage: sbatch -J strict41 run_strict.sh 41
C=$1
W=/bigdata/stajichlab/lshad003/wf_protein_space; P=/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
case $C in
  41) D=$W/results/step41s; L="step41a_strict step41b_strict step41c_strict step41d_strict"; MK="$D/genes $D/tmp";;
  40) D=$W/results/step40s; L="step40a_strict step40b_strict"; MK=$D;;
  42) D=$W/results/step42s; L="step42a_strict"; MK=$D;;
  *) echo "REFUSING: give 40, 41 or 42"; exit 1;;
esac
if [ -e $D ]; then echo "REFUSING: $D exists"; exit 1; fi
for s in $L; do if [ ! -s $W/scripts/$s.py ]; then echo "REFUSING: missing scripts/$s.py"; exit 1; fi; done
F=${L%% *}
grep -q makedirs $W/scripts/$F.py || mkdir -p $MK
cd $W
for s in $L; do echo "== $s"; date; $P scripts/$s.py || { echo "exit 1 ($s)"; exit 1; }; done
date; echo "exit code 0"
