#!/bin/bash
#SBATCH -J step44b
#SBATCH -p epyc -c 32 --mem 128G --time=2-00:00:00
#SBATCH --out /bigdata/stajichlab/lshad003/wf_protein_space/logs/step44b.%j.log
# Step 44b: strict EU reps vs K and KWP reps. MMseqs2 13-45111, -s 7.5, E <= 1e-3, alignment-mode 3, max-seqs 1000.
# Identity = matches / alignment length (seq-id-mode 0). Identity and coverage cutoffs are applied in Step 44c.
module load MMseqs2/13-45111
D=/bigdata/stajichlab/lshad003/wf_protein_space/results/step44
if [ -e $D/step44b_eu_vs_known.tsv ]; then echo "REFUSING: $D/step44b_eu_vs_known.tsv exists"; exit 1; fi
for F in $D/q_eu.faa $D/t_known.faa; do if [ ! -s $F ]; then echo "REFUSING: missing $F"; exit 1; fi; done
mkdir -p $D/db $D/tmp
mmseqs version
mmseqs createdb $D/q_eu.faa $D/db/q || { echo "exit 1 (createdb q)"; exit 1; }
mmseqs createdb $D/t_known.faa $D/db/t || { echo "exit 1 (createdb t)"; exit 1; }
mmseqs search $D/db/q $D/db/t $D/db/res $D/tmp -s 7.5 -e 1e-3 --alignment-mode 3 --max-seqs 1000 --threads 32 || { echo "exit 1 (search)"; exit 1; }
mmseqs convertalis $D/db/q $D/db/t $D/db/res $D/step44b_eu_vs_known.tsv --format-output "query,target,pident,alnlen,qstart,qend,qlen,tstart,tend,tlen,evalue,bits" --threads 32 || { echo "exit 1 (convertalis)"; exit 1; }
echo "done"
