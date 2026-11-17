#!/bin/bash -l
#SBATCH -J step47b
#SBATCH -p epyc -c 32 --mem 64G --time=1-00:00:00
#SBATCH --out /bigdata/stajichlab/lshad003/wf_protein_space/logs/step47b.%j.log
# Step 47b: homolog search for the Step 47a queries. For each froglet, the query proteins (results/step47/q/<froglet>.faa)
# against every protein of that froglet's own assemblies (the per-assembly Prodigal files listed in
# results/step47/targets.tsv; target names become <stem>__<gene>, terminal * removed). MMseqs2 13-45111, -s 7.5,
# E <= 1e-3, alignment-mode 3, max-seqs 300, no coverage filter in the search (-c 0); coverage is computed afterwards
# from the alignment columns. One froglet after another; databases are removed after each. Output
# results/step47/hits/<froglet>.tsv and results/step47/step47b_done.txt. Hits are written to hits_partial.<job id> and
# renamed to hits only when every froglet is done, so a failed job can simply be submitted again.
module load MMseqs2/13-45111
W=/bigdata/stajichlab/lshad003/wf_protein_space
D=$W/results/step47
if [ ! -s $D/targets.tsv ]; then echo "ABORT: missing $D/targets.tsv (run Step 47a first)"; exit 1; fi
if [ -e $D/hits ]; then echo "REFUSING: $D/hits exists"; exit 1; fi
command -v mmseqs > /dev/null || { echo "ABORT: mmseqs not found after module load"; exit 1; }
J=${SLURM_JOB_ID:-manual}; H=$D/hits_partial.$J; X=$D/tmp.$J
if [ -e $H ] || [ -e $X ]; then echo "REFUSING: $H or $X exists"; exit 1; fi
mkdir -p $H $X
hostname; date; mmseqs version
N=0
while IFS=$'\t' read -r F FILES <&3; do
  T=$X/$F; mkdir -p $T
  if [ ! -s $D/q/$F.faa ]; then echo "ABORT: missing $D/q/$F.faa"; exit 1; fi
  for P in $FILES; do
    if [ ! -s $P ]; then echo "ABORT: missing $P" >&2; exit 1; fi
    S=$(basename $P .aa.fa.gz); zcat $P | sed "/^>${S}__/! s/^>/>${S}__/" | tr -d '*'
  done > $T/t.faa
  mmseqs createdb $D/q/$F.faa $T/q > $T/log 2>&1 || { echo "exit 1 (createdb q, $F)"; exit 1; }
  mmseqs createdb $T/t.faa $T/t >> $T/log 2>&1 || { echo "exit 1 (createdb t, $F)"; exit 1; }
  mmseqs search $T/q $T/t $T/res $T/tmp -s 7.5 -e 1e-3 -c 0 --alignment-mode 3 --max-seqs 300 --threads 32 >> $T/log 2>&1 || { echo "exit 1 (search, $F)"; tail -n 5 $T/log; exit 1; }
  mmseqs convertalis $T/q $T/t $T/res $H/$F.tsv --format-output "query,target,pident,alnlen,qstart,qend,qlen,tstart,tend,tlen,evalue,bits" --threads 32 >> $T/log 2>&1 || { echo "exit 1 (convertalis, $F)"; exit 1; }
  N=$((N+1)); echo "$F queries $(grep -c '>' $D/q/$F.faa) targets $(grep -c '>' $T/t.faa) hits $(wc -l < $H/$F.tsv)"
  rm -rf $T
done 3< $D/targets.tsv
if [ $N -ne $(wc -l < $D/targets.tsv) ]; then echo "ABORT: $N froglets searched, $(wc -l < $D/targets.tsv) expected"; exit 1; fi
if [ -e $D/hits ]; then echo "REFUSING: $D/hits exists now; this run is in $H"; exit 1; fi
mv $H $D/hits && rmdir $X
echo "froglets searched: $N of $(wc -l < $D/targets.tsv)" > $D/step47b_done.txt; cat $D/step47b_done.txt
date; echo "exit 0"
