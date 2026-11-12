#!/bin/bash
# Step 43a test: DefenseFinder 3.0.0 on one metagenome (UHM102.35766, which carries the 368 kb element with a type I-E
# cas locus lacking cas1/cas2: positive control). Prodigal proteins; --db-type gembase keeps each contig a separate
# replicon (replicon = ID before the last underscore). Input staged to node-local /scratch.
W=/bigdata/stajichlab/lshad003/wf_protein_space
E=/bigdata/stajichlab/lshad003/condaenvs/defensefinder/bin
export PATH=$E:$PATH
S=UHM102.35766
P=$W/catalog/by_assembly_new/$S.aa.fa.gz
[ -s "$P" ] || P=/bigdata/stajichlab/shared/projects/Herptile/Metagenome/Fecal/Proteins/by_assembly/$S.aa.fa.gz
T=/scratch/$USER/step43a_$S; rm -rf $T; mkdir -p $T
zcat "$P" > $T/$S.faa
echo "input $P proteins $(grep -c '>' $T/$S.faa)"
O=$W/results/step43/defensefinder_test/$S; mkdir -p $O
defense-finder run --db-type gembase -w ${SLURM_CPUS_PER_TASK:-8} -o $O $T/$S.faa
ls -la $O
rm -rf $T
