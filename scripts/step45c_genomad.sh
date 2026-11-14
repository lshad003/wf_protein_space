#!/bin/bash
#SBATCH -J step45c
#SBATCH -p epyc -c 24 --mem 96G --time=2-00:00:00
#SBATCH --out /bigdata/stajichlab/lshad003/wf_protein_space/logs/step45c.%j.log
# Step 45c: geNomad end-to-end (database 1.9) on all contigs of the Step 45a representative MAGs, for whole-MAG
# prophage and plasmid content. Contig names are <bin>__<contig>.
D=/bigdata/stajichlab/lshad003/wf_protein_space/results/step45; E=/bigdata/stajichlab/lshad003/condaenvs
GDB=/srv/projects/db/genomad/1.9/genomad_db
if [ -e $D/genomad ]; then echo "REFUSING: $D/genomad exists"; exit 1; fi
if [ ! -s $D/reps_contigs.fna ]; then echo "REFUSING: run Step 45a first"; exit 1; fi
PATH=$E/genomad/bin:$PATH genomad --version
PATH=$E/genomad/bin:$PATH genomad end-to-end --cleanup --splits 8 -t 24 $D/reps_contigs.fna $D/genomad $GDB || { echo "exit 1 (genomad)"; exit 1; }
date; echo "exit code 0"
