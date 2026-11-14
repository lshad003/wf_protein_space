#!/bin/bash
#SBATCH -J step45b
#SBATCH -p epyc -c 24 --mem 128G --time=2-00:00:00
#SBATCH --out /bigdata/stajichlab/lshad003/wf_protein_space/logs/step45b.%j.log
# Step 45b: GTDB-Tk classify_wf (closest-reference ANI, RED) and geNomad end-to-end (whole-MAG prophage content) on
# the Step 45a representative MAGs. Usage: sbatch step45b_gtdbtk_genomad.sh <gtdbtk module> <GTDB-Tk data path>
MOD=$1; DB=$2
W=/bigdata/stajichlab/lshad003/wf_protein_space; D=$W/results/step45; E=/bigdata/stajichlab/lshad003/condaenvs
GDB=/srv/projects/db/genomad/1.9/genomad_db
if [ -z "$MOD" ] || [ ! -s "$DB/metadata/metadata.txt" ]; then echo "REFUSING: give a gtdbtk module and a GTDB-Tk data path"; exit 1; fi
if [ -e $D/gtdbtk ] || [ -e $D/genomad ]; then echo "REFUSING: $D/gtdbtk or $D/genomad exists"; exit 1; fi
if [ ! -s $D/reps.tsv ] || [ ! -s $D/reps_contigs.fna ]; then echo "REFUSING: run Step 45a first"; exit 1; fi
grep VERSION_DATA $DB/metadata/metadata.txt
module load $MOD
export GTDBTK_DATA_PATH=$DB
gtdbtk --version
gtdbtk classify_wf --genome_dir $D/genomes --extension fa --out_dir $D/gtdbtk --cpus 24 --pplacer_cpus 1 --skip_ani_screen || { echo "exit 1 (gtdbtk)"; exit 1; }
module unload $MOD
PATH=$E/genomad/bin:$PATH genomad --version
PATH=$E/genomad/bin:$PATH genomad end-to-end --cleanup --splits 8 -t 24 $D/reps_contigs.fna $D/genomad $GDB || { echo "exit 1 (genomad)"; exit 1; }
date; echo "exit code 0"
