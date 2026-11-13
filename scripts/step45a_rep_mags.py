# Step 45a: one representative MAG per 95% ANI species cluster (Step 38a) for Patrick Q2 (unknown load vs lineage
# novelty). Candidates = bins from the 88 catalog metagenomes only (a dRep winner may come from outside the 88).
# Representative = highest completeness - 5 x contamination (deposit tables), ties broken by larger genome size.
# Writes results/step45/reps.tsv, symlinks results/step45/genomes/<bin>.fa, and results/step45/reps_contigs.fna with
# contigs renamed <bin>__<contig> for geNomad.
import csv, os, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; M = R + "mag_deposit/"; D = R + "step45/"
def tsv(p): return csv.DictReader(open(p), delimiter="\t")
if os.path.exists(D + "reps.tsv"): raise SystemExit("REFUSING: " + D + "reps.tsv exists")
os.makedirs(D + "genomes", exist_ok=True)
S88 = {r["stem"] for r in tsv(W + "/metadata/samples_88_treatment.tsv")}
Q = {}
for t in ("wf22_mag1470_table_named.tsv", "wf23_mag_table.tsv", "wf24_mag_table.tsv"):
    for r in tsv(M + t): Q[r["bin"]] = (float(r["completeness"]), float(r["contamination"]))
C = collections.defaultdict(list); WOUT = NOQ = 0
for r in tsv(R + "step38/step38a_clusters.tsv"):
    if r["stem"] not in S88:
        WOUT += r["winner"] == "1"; continue
    if r["bin"] not in Q: NOQ += 1; continue
    C[r["species_cluster"]].append(r)
def size(b):
    return sum(len(l.strip()) for l in open(R + "step38/genomes/" + b + ".fa") if l[0] != ">")
out = open(D + "reps.tsv", "w"); fna = open(D + "reps_contigs.fna", "w"); NW = 0
out.write("species_cluster\tbin\tcohort\tstem\tanimal\tcompleteness\tcontamination\tscore\tsize_bp\tn_members_in88\tdrep_winner\tgtdb_classification\n")
for c in sorted(C):
    best = None
    for r in C[c]:
        cp, ct = Q[r["bin"]]; k = (cp - 5 * ct, size(r["bin"]))
        if best is None or k > best[0]: best = (k, r)
    (sc, sz), r = best; cp, ct = Q[r["bin"]]; b = r["bin"]; NW += r["winner"] == "1"
    out.write("\t".join(map(str, (c, b, r["cohort"], r["stem"], r["animal"], cp, ct, "%.2f" % sc, sz, len(C[c]), r["winner"], r["gtdb_classification"]))) + "\n")
    g = R + "step38/genomes/" + b + ".fa"; os.symlink(g, D + "genomes/" + b + ".fa")
    for l in open(g): fna.write(">" + b + "__" + l[1:].split()[0] + "\n" if l[0] == ">" else l)
out.close(); fna.close()
print("species clusters with a bin from the 88:", len(C), "| dRep winners from outside the 88:", WOUT, "| in-88 bins without a quality row:", NOQ, "| representatives that are the dRep winner:", NW)
