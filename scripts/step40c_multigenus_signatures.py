# Step 40c: is the multi-genus signal a few shared elements? Reps in step40a_reps.tsv.gz with genera_ge2f >= 2 (>= 2
# genera, each supported by members from >= 2 froglets). Reps with an identical set of species clusters (species_list)
# are probably one element or locus, so per class: reps, distinct species_list signatures, share of reps in the 5
# largest signatures, and those 5 with the GTDB genera of their species clusters (genus of each cluster's winner, 38a).
import gzip, csv, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; O = W + "/results/step40/"
GW = {}
for r in csv.DictReader(open(W + "/results/step38/step38a_clusters.tsv"), delimiter="\t"):
    if r["winner"] == "1":
        x = r["gtdb_classification"].split(";"); GW[r["species_cluster"]] = x[-2] if len(x) > 1 else "g__"
sig = collections.defaultdict(collections.Counter)
with gzip.open(O + "step40a_reps.tsv.gz", "rt") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if int(r["genera_ge2f"]) >= 2: sig[r["class"]][r["species_list"]] += 1
out = open(O + "step40c_multigenus_signatures.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); out.write(t + "\n")
for c in ("K", "KWP", "GU", "EU"):
    s = sig[c]; n = sum(s.values()); top = s.most_common(5); t5 = sum(v for _, v in top)
    say("== %s" % c, "reps", n, "signatures", len(s), "top-5 share %s" % ("%.1f%%" % (100.0 * t5 / n) if n else "NA"))
    for k, v in top:
        say("", v, ",".join(sorted({GW.get(x, "?") for x in k.split(",")})), k if len(k) <= 100 else k[:100] + "...")
out.close()
