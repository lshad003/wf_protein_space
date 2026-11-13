# Step 44a: inputs for Patrick Q5 at 30%. Query = strict EU 95% reps (step34a_rep_origin_v2_final.tsv, class4 EU and
# strict_final 1, 41,114); target = K and KWP 95% reps (fourway_classes_n88.tsv). Sequences from
# catalog/db/LsPS_AA_95_rep.fasta with stop codons removed. Positive controls = strict EU reps whose genes share a 50%
# family with K genes (Step 41a gene tables; 2,110 in Step 41d).
import gzip, csv, collections, os
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step44/"
def tsv(p): return csv.DictReader(open(p), delimiter="\t")
EU = {r["rep"] for r in tsv(R + "step34a_rep_origin_v2_final.tsv") if r["class4"] == "EU" and r["strict_final"] == "1"}
if len(EU) != 41114: raise SystemExit("ABORT: strict EU reps %d" % len(EU))
KN = {r["rep"]: r["class4"] for r in tsv(R + "fourway_classes_n88.tsv") if r["class4"] in ("K", "KWP")}
os.makedirs(D, exist_ok=True)
for p in ("q_eu.faa", "t_known.faa", "pos_controls_50fam_K.txt"):
    if os.path.exists(D + p): raise SystemExit("REFUSING: %s exists, nothing written" % (D + p))
q, t = open(D + "q_eu.faa", "w"), open(D + "t_known.faa", "w"); nq = nt = 0; out = None
for l in open(W + "/catalog/db/LsPS_AA_95_rep.fasta"):
    if l[0] == ">":
        r = l[1:].split()[0]; out = q if r in EU else t if r in KN else None
        if out is q: nq += 1
        elif out is t: nt += 1
        if out: out.write(">" + r + "\n")
    elif out:
        s = l.rstrip("\n").rstrip("*")
        if s: out.write(s + "\n")
q.close(); t.close()
EUF = collections.defaultdict(set); KF = set()
for s in [r["stem"] for r in tsv(W + "/metadata/samples_88_treatment.tsv")]:
    with gzip.open(R + "step41/genes/" + s + ".tsv.gz", "rt") as fh:
        next(fh)
        for l in fh:
            g, r, c, f = l.rstrip("\n").split("\t")
            if c == "EU": EUF[r].add(f)
            elif c == "K": KF.add(f)
PC = sorted(r for r, v in EUF.items() if v & KF)
open(D + "pos_controls_50fam_K.txt", "w").write("".join(r + "\n" for r in PC))
k = sum(1 for v in KN.values() if v == "K")
print("query EU reps written", nq, "of", len(EU), "| target reps written", nt, "of", len(KN), "(K", k, "KWP", len(KN) - k, ") | positive controls", len(PC))
