# Step 38a prep: pooled deposit MAGs of WF22, WF23 and WF24 as inputs for one cross-cohort dRep run. Deposit counts
# stay in Track B; the dereplicated set is new. Genomes decompressed as <bin>.fa; completeness and contamination
# from the deposit tables.
import os, gzip, glob, csv, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; M = W + "/results/mag_deposit/"; D = W + "/results/step38/"
G = D + "genomes/"
if os.path.exists(D + "genome_info.csv"): raise SystemExit("REFUSING: " + D + "genome_info.csv exists")
os.makedirs(G, exist_ok=True)
Q = {}
for t in ("wf22_mag1470_table_named.tsv", "wf23_mag_table.tsv", "wf24_mag_table.tsv"):
    with open(M + t) as fh:
        for r in csv.DictReader(fh, delimiter="\t"): Q[r["bin"]] = (r["completeness"], r["contamination"], r["gtdb_classification"])
rows = []; n = collections.Counter()
for coh, d in (("WF22", "wf22_deposit_fasta"), ("WF23", "wf23_deposit_fasta"), ("WF24", "wf24_deposit_fasta")):
    for f in sorted(glob.glob(M + d + "/*.fsa.gz")):
        b = os.path.basename(f)[:-len(".fsa.gz")]
        if b not in Q: raise SystemExit("ABORT: no table row for " + b)
        with gzip.open(f, "rt") as i, open(G + b + ".fa", "w") as o: o.write(i.read())
        rows.append((b, coh)); n[coh] += 1
print("genomes", dict(n), flush=True)
if n != collections.Counter({"WF22": 1470, "WF23": 276, "WF24": 1220}): raise SystemExit("ABORT: genome counts")
with open(D + "genome_list.txt", "w") as o: o.write("".join(G + b + ".fa\n" for b, _ in rows))
with open(D + "genome_info.csv", "w") as o:
    o.write("genome,completeness,contamination\n")
    for b, _ in rows: o.write("%s.fa,%s,%s\n" % (b, Q[b][0], Q[b][1]))
with open(D + "genome_cohort.tsv", "w") as o:
    o.write("genome\tbin\tcohort\tstem\tanimal\tgtdb_classification\n")
    for b, c in rows:
        s = b.split("_R.bin.")[0]; o.write("%s.fa\t%s\t%s\t%s\t%s\t%s\n" % (b, b, c, s, s.split(".")[0], Q[b][2]))
