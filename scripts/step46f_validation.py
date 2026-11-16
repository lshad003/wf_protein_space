# Step 46f: validation of the Step 46d within-species contrast (EU and GU reps undetected more often than K reps in froglets
# that carry the species). Same data and rules as Step 46d part (2b), with five changes.
# (1) Independent markers: each MAG's placed K reps are split at random (seed 46); half A gives species depth (median reads
#     / CDS length) and is not tested; half B is the K test set. MAGs with >= 100 placed K reps.
# (2) Strain similarity: each (MAG, froglet) cell is binned by the share of binning markers that have 0 reads there.
#     Binning markers are half-A reps with expected reads >= lambda in the MAG's source sample and depth there within
#     3-fold of the species depth, so reps that recruit poorly even in their own sample are not counted. Cells need >= 30
#     markers with expected reads >= lambda in the froglet. Bins: < 1%, 1 to 5%, 5 to 20%, >= 20%.
#     Under 1% means the froglet's strain has nearly all of the source strain's K genes at >= 95% identity, so misses there
#     are not explained by a diverged strain or sister lineage. Cells are binned on K genes, so K is low in that bin by
#     selection: read the EU and GU rates there as absolute rates, not as ratios to K.
# (3) Identity: a miss at >= 95% identity (results/step34r/matrix_c_id95_n88.tsv.gz) is rechecked at >= 90%
#     (matrix_c_id90_n88.tsv.gz); depth and expected reads always come from the >= 95% counts. Counts are primary
#     alignments against the whole catalog, so reads from a diverged allele that has its own representative go to that
#     representative: the >= 90% recheck is a lower bound on rescue.
# (4) Sampling: all samples summed per froglet, and one sample per froglet (WF22 month 2).
# (5) Depth consistency: one setting keeps only test reps whose depth in the MAG's source sample is within 3-fold of the
#     species depth there (as in Step 46d), which removes genes on contigs with discordant coverage. Bins are unchanged.
# GU, KWP and K half B are standardized to the EU mix over (MAG, froglet, expected-read bin) strata with >= 20 pairs, for
# misses at >= 95% and for misses that remain at >= 90%. The half-A row shows what each bin means; it is not a test set.
# Undetected at >= 90% identity still does not prove absence. Descriptive.
# Output results/step46/step46f_validation.txt (written as .part, renamed on success).
import os, gzip, csv, math, random, collections
import numpy as np
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step45/"; O = R + "step46/"
OUT = O + "step46f_validation.txt"; M95P = R + "step34r/matrix_c_id95_n88.tsv.gz"; M90P = R + "step34r/matrix_c_id90_n88.tsv.gz"
FAI = R + "step34r/LsPS_CDS_95_supported.fasta.fai"
os.makedirs(O, exist_ok=True)
if os.path.exists(OUT): raise SystemExit("REFUSING: " + OUT + " exists")
for p in (M95P, M90P, FAI, D + "reps.tsv", R + "clusters_95_n88.tsv"):
    if not os.path.exists(p): raise SystemExit("ABORT: missing " + p)
with gzip.open(M95P, "rt") as fh: stems = next(fh).rstrip("\n").split("\t")[1:]
sj = {s: j for j, s in enumerate(stems)}; an = [s.split(".", 1)[0] for s in stems]
ANI = sorted(set(an)); ai = {a: i for i, a in enumerate(ANI)}; nA = len(ANI)
meta = {x["stem"]: x for x in csv.DictReader(open(W + "/metadata/samples_88_treatment.tsv"), delimiter="\t")}
d22 = {x["stem"]: int(x["month"]) for x in csv.DictReader(open(W + "/metadata/wf22_design.tsv"), delimiter="\t")}
if [s for s in stems if s not in meta or (meta[s]["cohort"] == "WF22" and s not in d22)]: raise SystemExit("ABORT: sample missing from metadata")
ONE = [meta[s]["cohort"] != "WF22" or d22[s] == 2 for s in stems]
if sorted(a for a, k in zip(an, ONE) if k) != ANI: raise SystemExit("ABORT: one-sample set is not exactly one sample per froglet")
TMP = OUT + ".part"; out = open(TMP, "w")
def say(*a):
    t = "\t".join(str(v) for v in a); print(t, flush=True); out.write(t + "\n")
CLS = {}
with open(R + "step34a_rep_origin_v2_final.tsv") as fh:
    h = next(fh).rstrip("\n").split("\t"); ic, ifn = h.index("class4"), h.index("strict_final")
    for l in fh:
        f = l.rstrip("\n").split("\t")
        if f[ifn] == "1": CLS[f[0]] = f[ic]
if sum(1 for v in CLS.values() if v == "EU") != 41114: raise SystemExit("ABORT: expected 41,114 strict_final EU")
REPS = list(csv.DictReader(open(D + "reps.tsv"), delimiter="\t")); CT = {}
for r in REPS:
    for l in open(R + "step38/genomes/" + r["bin"] + ".fa"):
        if l[0] == ">": CT[(r["stem"], l[1:].split()[0])] = r["bin"]
INB = collections.defaultdict(set)
with open(R + "clusters_95_n88.tsv") as fh:
    for l in fh:
        r, m = l.rstrip("\n").split("\t")
        if r not in CLS: continue
        s, g = m.split("__", 1); b = CT.get((s, g.rsplit("_", 1)[0]))
        if b is not None: INB[r].add(b)
PL = {r: next(iter(bs)) for r, bs in INB.items() if len(bs) == 1}
NEED = sorted(PL); IDX = {r: i for i, r in enumerate(NEED)}; LEN = {}
with open(FAI) as fh:
    for l in fh:
        f = l.split("\t")
        if f[0] in IDX: LEN[f[0]] = int(f[1])
if len(LEN) != len(NEED): raise SystemExit("ABORT: CDS length missing for %d reps" % (len(NEED) - len(LEN)))
LV = np.array([LEN[r] for r in NEED], dtype=np.float32)
def load(path):
    with gzip.open(path, "rt") as fh:
        st = next(fh).rstrip("\n").split("\t")[1:]; M = np.zeros((len(NEED), len(st)), dtype=np.float32); seen = 0
        if st != stems: raise SystemExit("ABORT: sample columns differ in " + path)
        for l in fh:
            r, rest = l.split("\t", 1); i = IDX.get(r)
            if i is None: continue
            M[i] = np.array(rest.rstrip("\n").split("\t"), dtype=np.float32); seen += 1
    if seen != len(NEED): raise SystemExit("ABORT: %d reps missing from %s" % (len(NEED) - seen, path))
    return M
M95 = load(M95P); M90 = load(M90P)
if float((M90 < M95).mean()) > 0.001: raise SystemExit("ABORT: >= 90% counts fall below >= 95% counts in more than 0.1% of cells")
def amat(sel):
    A = np.zeros((len(stems), nA), dtype=np.float32)
    for j, a in enumerate(an):
        if sel[j]: A[j, ai[a]] = 1
    return A
CL = ("EU", "GU", "KWP", "K"); BY = collections.defaultdict(lambda: {c: [] for c in CL})
for r, b in PL.items():
    if CLS[r] in BY[b]: BY[b][CLS[r]].append(IDX[r])
SRC = {r["bin"]: r["stem"] for r in REPS}
OKB = [b for b in sorted(BY) if len(BY[b]["K"]) >= 100 and SRC[b] in sj]
rnd = random.Random(46); KA = {}; KB = {}
for b in OKB:
    k = sorted(BY[b]["K"]); rnd.shuffle(k); KA[b] = np.array(k[:len(k) // 2]); KB[b] = np.array(k[len(k) // 2:])
say("samples", len(stems), "froglets", nA, "MAGs with >= 100 placed K reps", len(OKB), "of", len(REPS),
    "| marker reps (half A) %d, K test reps (half B) %d" % (sum(len(KA[b]) for b in OKB), sum(len(KB[b]) for b in OKB)))
def tab(): return collections.defaultdict(lambda: np.zeros((nA, 4)))
BN = ("all binned cells", "markers missed < 1%", "markers missed 1 to 5%", "markers missed 5 to 20%", "markers missed >= 20%")
def sign(pairs):
    gt = sum(1 for a, b in pairs if b > a); lt = sum(1 for a, b in pairs if b < a); n = gt + lt
    p = min(1.0, 2 * sum(math.comb(n, k) for k in range(min(gt, lt) + 1)) / 2 ** n) if n else float("nan")
    md = lambda v: "%.3f" % np.median(v) if v else "NA"
    return ("MAGs %d" % len(pairs), "EU higher %d, lower %d, equal %d" % (gt, lt, len(pairs) - n), "sign test p %.2g" % p,
            "median K % " + md([100 * a for a, b in pairs]), "median EU % " + md([100 * b for a, b in pairs]))
pc = lambda a, b: "%.3f" % (100 * a / b) if b else "NA"
ALL = [True] * len(stems)
for nm, sel, lam, dc in (("all samples", ALL, 10, 0), ("all samples", ALL, 30, 0), ("one sample per froglet", ONE, 10, 0),
                         ("all samples, source depth within 3-fold", ALL, 10, 1)):
    A = amat(sel); MA = M95 @ A; MB = M90 @ A; T = tab(); Z = tab(); Q = tab(); BINV = {}; HA = {}
    for b in OKB:
        js = sj[SRC[b]]; ka = KA[b]; d = np.median(MA[ka] / LV[ka, None], axis=0); ds = float(np.median(M95[ka, js] / LV[ka]))
        d[ai[SRC[b].split(".", 1)[0]]] = 0.0
        ra = M95[ka, js] / LV[ka]; km = ka[(ds * LV[ka] >= lam) & (ra >= ds / 3) & (ra <= 3 * ds)]
        ta = LV[km, None] * d[None, :] >= lam; nt = ta.sum(0)
        za = ta & (MA[km] == 0); HA[b] = np.stack([nt, za.sum(0), (za & (MB[km] == 0)).sum(0)], axis=1)
        BINV[b] = np.where(nt >= 30, np.digitize(za.sum(0) / np.maximum(nt, 1), [0.01, 0.05, 0.20]), -1)
        for ci, c in enumerate(CL):
            ix = KB[b] if c == "K" else np.array(BY[b][c], dtype=int)
            if not len(ix): continue
            ok = (ds * LV[ix] >= lam) & (M95[ix, js] >= 1); r = M95[ix, js] / LV[ix]
            ix = ix[ok & (r >= ds / 3) & (r <= 3 * ds)] if dc else ix[ok]
            if not len(ix): continue
            X = LV[ix, None] * d[None, :]; t = X >= lam; z = t & (MA[ix] == 0); q = z & (MB[ix] == 0); eb = np.digitize(X, [3 * lam, 10 * lam])
            for e in range(3):
                mk = t & (eb == e); T[(b, e)][:, ci] += mk.sum(0); Z[(b, e)][:, ci] += (z & mk).sum(0); Q[(b, e)][:, ci] += (q & mk).sum(0)
    KEYS = list(T)
    def crude(XX, ci, keys, rvs):
        return sum(XX[s][np.isin(BINV[s[0]], rvs), ci].sum() for s in keys)
    def match(ci, keys, rvs, ZZ):
        w = ez = sz = 0.0
        for s in keys:
            k = (T[s][:, ci] >= 20) & (T[s][:, 0] > 0) & np.isin(BINV[s[0]], rvs)
            w += T[s][k, 0].sum(); ez += ZZ[s][k, 0].sum(); sz += (T[s][k, 0] * ZZ[s][k, ci] / T[s][k, ci]).sum()
        return w, ez, sz
    say("== " + nm + ", lambda %d" % lam, "cells", "class", "testable rep x froglet pairs", "undetected at >= 95%", "% undetected at >= 95%",
        "% still undetected at >= 90%", "EU % in the matched strata", "class % standardized to the EU mix",
        "EU % at >= 90% in the matched strata", "class % at >= 90% standardized to the EU mix", "% of EU pairs matched")
    for k in range(-1, 4):
        rvs = (0, 1, 2, 3) if k < 0 else (k,); nc = sum(int(np.isin(BINV[b], rvs).sum()) for b in OKB); te = crude(T, 0, KEYS, rvs)
        ha = sum(HA[b][np.isin(BINV[b], rvs)].sum(0) for b in OKB)
        say(BN[k + 1], nc, "K (half A, binning markers)", int(ha[0]), int(ha[1]), pc(ha[1], ha[0]), pc(ha[2], ha[0]), "-", "-", "-", "-", "-")
        for ci, c in enumerate(CL):
            t = crude(T, ci, KEYS, rvs); z = crude(Z, ci, KEYS, rvs); q = crude(Q, ci, KEYS, rvs)
            w, ez, sz = match(ci, KEYS, rvs, Z); w, eq, sq = match(ci, KEYS, rvs, Q)
            mt = ("-",) * 5 if ci == 0 else ((pc(ez, w), pc(sz, w), pc(eq, w), pc(sq, w), "%.1f" % (100 * w / te)) if w and te else ("NA",) * 4 + ("0.0",))
            say(BN[k + 1], nc, "K (half B)" if c == "K" else c, int(t), int(z), pc(z, t), pc(q, t), *mt)
    for k in (-1, 0):
        rvs = (0, 1, 2, 3) if k < 0 else (k,)
        for ZZ, lab in ((Z, "undetected at >= 95%"), (Q, "still undetected at >= 90%")):
            pr = []
            for b in OKB:
                w, ez, sz = match(3, [(b, e) for e in range(3) if (b, e) in T], rvs, ZZ)
                if w >= 100: pr.append((sz / w, ez / w))
            say("== " + nm + ", lambda %d, per MAG, EU vs matched K (half B), " % lam + lab, BN[k + 1], *sign(pr))
out.close(); os.replace(TMP, OUT)
