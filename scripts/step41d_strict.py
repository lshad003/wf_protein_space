# STRICT VARIANT (2026-11-12): K, KWP, GU limited to strict_final 1 reps (the 1,359,273-rep catalog); outputs in *s/ folders.
# Step 41d: Patrick Q5 at 50% recounted on unique strict EU reps (Step 41b counted rep x family incidences), and how
# often a 95% cluster's genes fall in more than one 50% family, by class. Reads the Step 41a gene tables (gene, rep95,
# class, fam50) for the 88 metagenomes. Known = K genes, then K or KWP genes, in the same 50% family.
import gzip, csv, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; O = W + "/results/step41s/"
S = [r["stem"] for r in csv.DictReader(open(W + "/metadata/samples_88_treatment.tsv"), delimiter="\t")]
F1, SPL = {}, set(); NC, SC = collections.Counter(), collections.Counter()
EUF = collections.defaultdict(set); KF, KWF = set(), set()
for s in S:
    with gzip.open(O + "genes/" + s + ".tsv.gz", "rt") as fh:
        next(fh)
        for l in fh:
            g, r, c, f = l.rstrip("\n").split("\t"); p = F1.get(r)
            if p is None: F1[r] = f; NC[c] += 1
            elif p != f and r not in SPL: SPL.add(r); SC[c] += 1
            if c == "EU": EUF[r].add(f)
            elif c == "K": KF.add(f)
            elif c == "KWP": KWF.add(f)
    print("read", s, flush=True)
out = open(O + "step41d_q5_unique.txt", "w")
def say(*a):
    t = "\t".join(str(v) for v in a); print(t, flush=True); out.write(t + "\n")
say("95% clusters seen", len(F1), "| with genes in > 1 50% family", len(SPL), "%.2f%%" % (100.0 * len(SPL) / len(F1)))
for c in ("K", "KWP", "GU", "EU", "other"): say("  class", c, "clusters", NC[c], "split across 50% families", SC[c], "%.2f%%" % (100.0 * SC[c] / NC[c] if NC[c] else 0))
KA = KF | KWF; eu = len(EUF); inc = sum(len(v) for v in EUF.values())
k = sum(1 for v in EUF.values() if v & KF); ka = sum(1 for v in EUF.values() if v & KA)
say("strict EU reps seen", eu, "| EU rep x 50% family incidences", inc, "(the 41b Q5 line counted incidences)")
say("Patrick Q5 at 50%: unique EU reps sharing a 50% family with K genes", k, "%.2f%%" % (100.0 * k / eu), "| with K or KWP genes", ka, "%.2f%%" % (100.0 * ka / eu))
out.close()
