# STRICT VARIANT (2026-11-12): K, KWP, GU limited to strict_final 1 reps (the 1,359,273-rep catalog); outputs in *s/ folders.
# Step 41a: whole-catalog gene table, split by sample. Every gene in clusters_95_n88.tsv (40,257,962 members) gets its
# 95% representative, the representative's class (EU = strict_final EU reps, 41,114; K, KWP, GU = class4 from
# fourway_classes_n88.tsv; anything else "other") and its 50% family (clusters_50_n88.tsv, rep50 member). Output
# results/step41/genes/<stem>.tsv.gz (gene, rep95, class, fam50) for the gene-order steps; checks that every gene has
# both a 95% cluster and a 50% family and that every stem is one of the 88.
import os, csv, gzip, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; O = R + "step41s/genes/"; T = R + "step41s/tmp/"
os.makedirs(O, exist_ok=True); os.makedirs(T, exist_ok=True)
def tsv(p): return csv.DictReader(open(p), delimiter="\t")
EU = {r["rep"] for r in tsv(R + "step34a_rep_origin_v2_final.tsv") if r["class4"] == "EU" and r["strict_final"] == "1"}
if len(EU) != 41114: raise SystemExit("ABORT: strict_final EU reps %d" % len(EU))
STRICT = set()
for _l in open(R + "step34a_rep_origin_v2_final.tsv"):
    _f = _l.rstrip("\n").split("\t")
    if _f[-1] == "1": STRICT.add(_f[0])
CL = {r["rep"]: r["class4"] for r in tsv(R + "fourway_classes_n88.tsv") if r["class4"] in ("K", "KWP", "GU") and r["rep"] in STRICT}
S = [r["stem"] for r in tsv(W + "/metadata/samples_88_treatment.tsv")]
def split(src, ext, fmt):
    fh = {s: open(T + s + ext, "w") for s in S}; n = 0
    with open(src) as f:
        for l in f:
            r, m = l.rstrip("\n").split("\t"); s = m.split("__", 1)[0]
            if s not in fh:
                for h in fh.values(): h.close()
                raise SystemExit("ABORT: member %s from a stem outside the 88" % m)
            fh[s].write(fmt(r, m)); n += 1
    for h in fh.values(): h.close()
    return n
n95 = split(R + "clusters_95_n88.tsv", ".95", lambda r, m: "%s\t%s\t%s\n" % (m, r, "EU" if r in EU else CL.get(r, "other")))
n50 = split(R + "clusters_50_n88.tsv", ".50", lambda r, m: "%s\t%s\n" % (m, r))
print("members 95%", n95, "| members 50%", n50, flush=True)
tot = collections.Counter(); miss95 = miss50 = 0
for s in S:
    F = dict(l.rstrip("\n").split("\t") for l in open(T + s + ".50"))
    with gzip.open(O + s + ".tsv.gz", "wt") as o, open(T + s + ".95") as f95:
        o.write("gene\trep95\tclass\tfam50\n")
        for l in f95:
            g, r, c = l.rstrip("\n").split("\t"); f = F.pop(g, None)
            if f is None: miss50 += 1; f = "NA"
            o.write("%s\t%s\t%s\t%s\n" % (g, r, c, f)); tot[c] += 1
    miss95 += len(F); os.remove(T + s + ".50"); os.remove(T + s + ".95")
print("genes by class", dict(tot), "| genes without a 50% family", miss50, "| in 50% table but not 95%", miss95)
