# Step 45d: per-MAG gene composition for the Step 45a representative MAGs, strict universe (Step 41a strict gene tables:
# K, KWP, GU, EU = strict_final reps, anything else other), with geNomad (Step 45c, DB 1.9) virus and plasmid content.
# A gene is viral if its midpoint lies in a virus region (whole virus contig, or provirus coordinates). EU and GU
# fractions use strict-class genes as denominator. Taxonomic novelty is joined later from GTDB-Tk (Step 45b).
# Output results/step45/step45d_mag_table.tsv.
import csv, gzip, os, collections, statistics
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step45/"; G41 = R + "step41s/genes/"
NEW = W + "/catalog/by_assembly_new"; OLD = "/bigdata/stajichlab/shared/projects/Herptile/Metagenome/Fecal/Proteins/by_assembly"
OUT = D + "step45d_mag_table.tsv"
if os.path.exists(OUT): raise SystemExit("REFUSING: " + OUT + " exists")
REPS = list(csv.DictReader(open(D + "reps.tsv"), delimiter="\t"))
CT = {}; CLEN = {}
for r in REPS:
    b = r["bin"]; s = r["stem"]; cur = None; CLEN[b] = {}
    for l in open(R + "step38/genomes/" + b + ".fa"):
        if l[0] == ">": cur = l[1:].split()[0]; CT[(s, cur)] = b; CLEN[b][cur] = 0
        else: CLEN[b][cur] += len(l.strip())
VR = collections.defaultdict(list); VBP = collections.Counter(); S45 = D + "genomad/reps_contigs_summary/reps_contigs_"
for r in csv.DictReader(open(S45 + "virus_summary.tsv"), delimiter="\t"):
    b, c = r["seq_name"].split("|")[0].split("__", 1)
    s, e = (1, CLEN[b][c]) if r["coordinates"] in ("NA", "") else map(int, r["coordinates"].split("-"))
    VR[(b, c)].append((s, e)); VBP[b] += e - s + 1
PL = collections.Counter()
for r in csv.DictReader(open(S45 + "plasmid_summary.tsv"), delimiter="\t"):
    b, c = r["seq_name"].split("__", 1); PL[b] += CLEN[b][c]
CLS = ("K", "KWP", "GU", "EU", "other")
N = {r["bin"]: collections.Counter() for r in REPS}; NV = {r["bin"]: collections.Counter() for r in REPS}; miss = 0
for s in sorted({r["stem"] for r in REPS}):
    gm = {}
    with gzip.open(G41 + s + ".tsv.gz", "rt") as fh:
        next(fh)
        for l in fh:
            g, rep, c, f = l.rstrip("\n").split("\t"); gm[g] = c
    p = NEW + "/" + s + ".aa.fa.gz"
    if not os.path.exists(p): p = OLD + "/" + s + ".aa.fa.gz"
    with gzip.open(p, "rt") as fh:
        for l in fh:
            if l[0] != ">": continue
            f = l[1:].rstrip("\n").split(" # "); gid = f[0].strip(); c = gid.rsplit("_", 1)[0]; b = CT.get((s, c))
            if b is None: continue
            k = gm.get(s + "__" + gid)
            if k is None: miss += 1; continue
            N[b][k] += 1; m = (int(f[1]) + int(f[2])) / 2
            if any(a <= m <= z for a, z in VR.get((b, c), ())): NV[b][k] += 1
def fr(a, b): return "%.5f" % (a / b) if b else "NA"
EF, GF, VF = [], [], []
with open(OUT, "w") as o:
    cols = ["species_cluster", "bin", "cohort", "stem", "animal", "completeness", "contamination", "size_bp", "n_contigs", "gtdb_classification_deposit"]
    o.write("\t".join(cols + ["genes_" + k for k in CLS] + ["viral_" + k for k in CLS] +
                      ["eu_frac_strict", "eu_frac_strict_nonviral", "gu_frac_strict", "viral_bp_frac", "plasmid_bp_frac"]) + "\n")
    for r in REPS:
        b = r["bin"]; n = N[b]; v = NV[b]; st = sum(n[k] for k in CLS[:4]); sv = st - sum(v[k] for k in CLS[:4]); sz = sum(CLEN[b].values())
        row = [r["species_cluster"], b, r["cohort"], r["stem"], r["animal"], r["completeness"], r["contamination"], sz, len(CLEN[b]), r["gtdb_classification"]]
        row += [n[k] for k in CLS] + [v[k] for k in CLS]
        row += [fr(n["EU"], st), fr(n["EU"] - v["EU"], sv), fr(n["GU"], st), fr(min(VBP[b], sz), sz), fr(PL[b], sz)]
        o.write("\t".join(map(str, row)) + "\n")
        if st: EF.append(n["EU"] / st); GF.append(n["GU"] / st)
        VF.append(min(VBP[b], sz) / sz)
print("MAGs", len(REPS), "| genes on MAG contigs missing from 41a", miss, "| median EU fraction of strict genes %.4f" % statistics.median(EF),
      "| median GU fraction %.4f" % statistics.median(GF), "| MAGs with any viral region", sum(1 for x in VF if x > 0), "| median viral bp fraction %.4f" % statistics.median(VF))
