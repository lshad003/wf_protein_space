# Step 37f: abundance of EU representatives. TPM within the strict_final microbial catalog (reads per kb of CDS,
# scaled per sample), averaged per froglet; sensitivity with effective length = CDS + 150 bp (read overhang).
# Counts: results/step34r/matrix_c_id95_n88.tsv.gz (c_id95). Joined with Step 37e spread.
import os, gzip
import numpy as np
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step37f/"
OUT = D + "eu_abundance.tsv"
if os.path.exists(OUT): raise SystemExit("REFUSING: " + OUT + " exists")
os.makedirs(D, exist_ok=True)
LOG = open(D + "step37f_summary.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); LOG.write(t + "\n"); LOG.flush()
def tsv(p):
    with open(p) as fh:
        h = next(fh).rstrip("\n").split("\t")
        for l in fh: yield dict(zip(h, l.rstrip("\n").split("\t")))
COH = {r["stem"]: r["cohort"] for r in tsv(W + "/metadata/samples_88_treatment.tsv")}
CLS = {r["rep"]: r["class4"] for r in tsv(R + "step34a_rep_origin_v2_final.tsv") if r["strict_final"] == "1"}
if len(COH) != 88 or len(CLS) != 1359273: raise SystemExit("ABORT: samples %d reps %d" % (len(COH), len(CLS)))
LEN = {}
with open(R + "supported_cds_lengths.tsv") as fh:
    for l in fh:
        a, b = l.split()
        if a in CLS: LEN[a] = int(b)
if len(LEN) != len(CLS): raise SystemExit("ABORT: %d reps without a CDS length" % (len(CLS) - len(LEN)))
reps = []; X = np.zeros((len(CLS), 88), dtype=np.float32)
with gzip.open(R + "step34r/matrix_c_id95_n88.tsv.gz", "rt") as fh:
    h = next(fh).rstrip("\n").split("\t")[1:]
    if len(h) != 88 or set(h) != set(COH): raise SystemExit("ABORT: matrix columns")
    for l in fh:
        r, rest = l.split("\t", 1)
        if r in CLS: X[len(reps)] = np.array(rest.split(), dtype=np.float32); reps.append(r)
if len(reps) != len(CLS): raise SystemExit("ABORT: %d strict reps not in the matrix" % (len(CLS) - len(reps)))
say("strict_final reps", len(reps), "samples", len(h), "total reads on them", int(X.sum()))
an = [s.split(".", 1)[0] for s in h]; A = sorted(set(an)); ai = {a: i for i, a in enumerate(A)}
G = np.zeros((88, len(A)), dtype=np.float32)
for j, a in enumerate(an): G[j, ai[a]] = 1.0
G5 = G.copy(); G = G / G.sum(axis=0)
ACOH = {a: COH[s] for s, a in zip(h, an)}
Lkb = np.array([LEN[r] for r in reps], dtype=np.float32) / 1000.0
cls = np.array([CLS[r] for r in reps])
def froglet_tpm(eff):
    rpk = X / eff[:, None]
    return (rpk / rpk.sum(axis=0) * 1e6) @ G
AT = froglet_tpm(Lkb); MEAN = AT.mean(1); MED = np.median(AT, 1)
MEAN2 = froglet_tpm(Lkb + 0.15).mean(1)
N5 = ((X >= 5).astype(np.float32) @ G5 > 0).sum(1)
COHM = {c: AT[:, [ai[a] for a in A if ACOH[a] == c]].mean(1) for c in sorted(set(ACOH.values()))}
def pct_rank(v):
    o = np.argsort(v, kind="stable"); r = np.empty(len(v)); r[o] = np.arange(len(v)); return 100.0 * r / (len(v) - 1)
PR, PR2 = pct_rank(MEAN), pct_rank(MEAN2)
say("froglets", len(A), "cohorts", ",".join("%s %d" % (c, sum(1 for a in A if ACOH[a] == c)) for c in COHM))
SP = {r["rep"]: r for r in tsv(R + "step37e/eu_cluster_spread.tsv")}
eu = cls == "EU"; rec = np.array([SP.get(r, {}).get("recurrent_family") == "1" for r in reps])
say("== class, reps, median / 90th / 99th pct of froglet-mean TPM, median of froglet-median TPM, "
    "% in top 1% of all strict reps (CDS length), same with CDS + 150 bp, median froglets with >= 5 reads")
for name, m in (("K", cls == "K"), ("KWP", cls == "KWP"), ("GU", cls == "GU"), ("EU", eu), ("EU_recurrent_family", eu & rec)):
    if not m.any(): say(name, 0); continue
    say(name, int(m.sum()), *["%.3f" % np.percentile(MEAN[m], q) for q in (50, 90, 99)], "%.3f" % np.median(MED[m]),
        "%.2f" % (100.0 * (PR[m] >= 99).mean()), "%.2f" % (100.0 * (PR2[m] >= 99).mean()), int(np.median(N5[m])))
F = ("family30", "recurrent_family", "animals", "distinct_seq", "top_seq_share")
H = ["rep", "cds_bp", "mean_tpm", "median_tpm", "mean_tpm_cds150", "pct_rank_all", "pct_rank_all_cds150",
     "froglets_ge5_reads"] + ["mean_tpm_" + c for c in COHM] + ["spread_" + f for f in F]
rows = []
for i in np.where(eu)[0]:
    s = SP.get(reps[i], {})
    rows.append([reps[i], LEN[reps[i]], "%.3f" % MEAN[i], "%.3f" % MED[i], "%.3f" % MEAN2[i], "%.2f" % PR[i], "%.2f" % PR2[i],
                 int(N5[i])] + ["%.3f" % COHM[c][i] for c in COHM] + [s.get(f, "-") for f in F])
with open(OUT, "w") as o:
    o.write("\t".join(H) + "\n")
    for r in sorted(rows, key=lambda r: -float(r[2])): o.write("\t".join(map(str, r)) + "\n")
for key, lab in ((3, "median"), (2, "mean")):
    say("== top 20 EU reps by froglet-%s TPM: %s" % (lab, ", ".join(H)))
    for r in sorted(rows, key=lambda r: (-float(r[key]), r[0]))[:20]: say(*r)
LOG.close()
