#!/bin/bash
#SBATCH -J step45b
#SBATCH -p stajichlab -c 24 --mem 128G --time=2-00:00:00
#SBATCH --out /bigdata/stajichlab/lshad003/wf_protein_space/logs/step45b.%j.log
# Step 45b: GTDB-Tk classify_wf on the Step 45a representative MAGs (GTDB-Tk 2.8.0 runs its own ANI step; species calls use
# post-placement ANI). Usage: sbatch step45b_gtdbtk.sh <gtdbtk module> <GTDB-Tk data path>
MOD=$1; DB=$2
D=/bigdata/stajichlab/lshad003/wf_protein_space/results/step45
if [ -z "$MOD" ] || [ ! -s "$DB/metadata/metadata.txt" ]; then echo "REFUSING: give a gtdbtk module and a GTDB-Tk data path"; exit 1; fi
if [ -e $D/gtdbtk ]; then echo "REFUSING: $D/gtdbtk exists"; exit 1; fi
if [ ! -s $D/reps.tsv ]; then echo "REFUSING: run Step 45a first"; exit 1; fi
grep VERSION_DATA $DB/metadata/metadata.txt
module load $MOD
export GTDBTK_DATA_PATH=$DB
gtdbtk --version
gtdbtk classify_wf --genome_dir $D/genomes --extension fa --out_dir $D/gtdbtk --cpus 24 --pplacer_cpus 1 || { echo "exit 1 (gtdbtk)"; exit 1; }
date; echo "exit code 0"
