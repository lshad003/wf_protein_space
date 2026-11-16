# Step 46d: do unknown proteins differ between froglets because bacterial species differ, or because shared species carry
# different genes? Reads counted at >= 95% identity (results/step34r/matrix_c_id95_n88.tsv.gz, Step 34r); CDS lengths from
# results/step34r/LsPS_CDS_95_supported.fasta.fai. Replaces the read-based parts of Steps 46b and 46c, which used the
# unfiltered matrices retired on 2026-10-21. Reps = strict_final, placed in a representative MAG (results/step45/reps.tsv)
# when members lie in exactly one of the 416. Froglet = stem prefix; reads summed over all of a froglet's samples.
# (1) The Step 34c3 assembly-restricted WF22 reps (results/step34q/eggmass_restricted_{EU,K}.tsv; 948 and 616) under the
#     Step 34c3 read rule: a froglet has the rep if any retained sample (WF22 months shared by all froglets) has >= 5 reads.
# (2a) Species depth in a froglet = median over the MAG's K reps of reads / CDS length (MAGs with >= 50 K reps). Species
#     present if a 1 kb gene would get >= lambda reads. Spearman of MAG EU and GU share (Step 45e) with prevalence.
# (2b) Within species: for each placed rep detected in the MAG's source sample (expected >= lambda, >= 1 read) and each
#     other froglet where expected reads (species depth x CDS length) >= lambda: undetected = 0 reads. Rates by class,
#     crude and standardized to the EU mix over (MAG, froglet, expected-read bin) strata with >= 20 pairs of the class;
#     Poisson floor = mean exp(-expected). Undetected means absent or diverged beyond 95% identity. lambda 10 and 30, and
#     lambda 10 keeping only reps whose source-sample depth is within 3-fold of the species depth. Descriptive.
# Output results/step46/step46d_within_species.txt (written as .part, renamed on success).
import os, gzip, csv, math, collections
import numpy as np
from scipy.stats import spearmanr
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step45/"; O = R + "step46/"
OUT = O + "step46d_within_species.txt"; MAT = R + "step34r/matrix_c_id95_n88.tsv.gz"
FAI = R + "step34r/LsPS_CDS_95_supported.fasta.fai"; Q = R + "step34q/eggmass_restricted_%s.tsv"
os.makedirs(O, exist_ok=True)
if os.path.exists(OUT): raise SystemExit("REFUSING: " + OUT + " exists")
for p in (MAT, FAI, Q % "EU", Q % "K", D + "reps.tsv", D + "step45e_joined.tsv", R + "clusters_95_n88.tsv"):
    if not os.path.exists(p): raise SystemExit("ABORT: missing " + p)
LST = {c: [(x["rep"], x["group"]) for x in csv.DictReader(open(Q % c), delimiter="\t") if x["group"].startswith("WF22")] for c in ("EU", "K")}
if (len(LST["EU"]), len(LST["K"])) != (948, 616): raise SystemExit("ABORT: saved lists are not 948 EU and 616 K")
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
NEED = sorted(set(PL) | {r for c in LST for r, g in LST[c]}); IDX = {r: i for i, r in enumerate(NEED)}; LEN = {}
with open(FAI) as fh:
    for l in fh:
        f = l.split("\t")
        if f[0] in IDX: LEN[f[0]] = int(f[1])
if len(LEN) != len(NEED): raise SystemExit("ABORT: CDS length missing for %d reps" % (len(NEED) - len(LEN)))
LV = np.array([LEN[r] for r in NEED], dtype=np.float32)
with gzip.open(MAT, "rt") as fh:
    stems = next(fh).rstrip("\n").split("\t")[1:]; M = np.zeros((len(NEED), len(stems)), dtype=np.float32); seen = 0
    for l in fh:
        r, rest = l.split("\t", 1); i = IDX.get(r)
        if i is None: continue
        M[i] = np.array(rest.rstrip("\n").split("\t"), dtype=np.float32); seen += 1
if seen != len(NEED): raise SystemExit("ABORT: %d reps missing from the c_id95 matrix" % (len(NEED) - seen))
sj = {s: j for j, s in enumerate(stems)}; an = [s.split(".", 1)[0] for s in stems]
ANI = sorted(set(an)); ai = {a: i for i, a in enumerate(ANI)}
A = np.zeros((len(stems), len(ANI)), dtype=np.float32)
for j, a in enumerate(an): A[j, ai[a]] = 1
MA = M @ A
n1 = collections.Counter(CLS[r] for r in PL)
say("samples", len(stems), "froglets", len(ANI), "strict reps placed in one MAG: K %d, KWP %d, GU %d, EU %d" % (n1["K"], n1["KWP"], n1["GU"], n1["EU"]))
meta = {x["stem"]: x for x in csv.DictReader(open(W + "/metadata/samples_88_treatment.tsv"), delimiter="\t")}
d22 = {x["stem"]: (x["animal"], int(x["month"])) for x in csv.DictReader(open(W + "/metadata/wf22_design.tsv"), delimiter="\t")}
w22 = [s for s in stems if meta[s]["cohort"] == "WF22"]; mon = collections.defaultdict(set)
for s in w22: mon[d22[s][0]].add(d22[s][1])
shared = set.intersection(*mon.values()); keep = [s for s in w22 if d22[s][1] in shared]
emA = {d22[s][0]: meta[s]["egg_mass_cohort"] for s in keep}; W22 = sorted(emA)
cols = {a: [sj[s] for s in keep if d22[s][0] == a] for a in W22}
say("(1) WF22 months", sorted(shared), "froglets", len(W22), "| class", "egg mass", "assembly-restricted reps (Step 34c3)",
    ">= 5 reads in a froglet of another egg mass", "at most 1 to 4 reads there", "0 reads there", "also restricted by the read rule")
for c in ("EU", "K"):
    for e in sorted(set(emA.values())) + ["all"]:
        n = hi = lo = ze = both = 0
        for r, g in LST[c]:
            if e != "all" and g != e: continue
            row = M[IDX[r]]; n += 1
            oth = max(float(row[cols[a]].max()) for a in W22 if emA[a] != g)
            own = sum(float(row[cols[a]].max()) >= 5 for a in W22 if emA[a] == g); na = sum(1 for a in W22 if emA[a] == g)
            hi += oth >= 5; lo += 0 < oth < 5; ze += oth == 0; both += oth < 5 and own >= 3 and own >= 0.5 * na
        say("", c, e, n, hi, lo, ze, both)
CL = ("EU", "GU", "KWP", "K"); BY = collections.defaultdict(lambda: {c: [] for c in CL})
for r, b in PL.items():
    if CLS[r] in BY[b]: BY[b][CLS[r]].append(IDX[r])
SRC = {r["bin"]: (r["stem"], r["cohort"]) for r in REPS}
OKB = [b for b in sorted(BY) if len(BY[b]["K"]) >= 50 and SRC[b][0] in sj]
say("MAGs with >= 50 placed K reps and a source sample in the matrix", len(OKB), "of", len(REPS))
DEP = {}; DSRC = {}
for b in OKB:
    k = np.array(BY[b]["K"]); DEP[b] = np.median(MA[k] / LV[k, None], axis=0); DSRC[b] = float(np.median(M[k, sj[SRC[b][0]]] / LV[k]))
J = {x["bin"]: x for x in csv.DictReader(open(D + "step45e_joined.tsv"), delimiter="\t")}
coh = {a: meta[s]["cohort"] for s, a in zip(stems, an)}
CM = {c: np.array([coh[a] == c for a in ANI]) for c in set(coh.values())}
for lam in (10, 30):
    P = {b: DEP[b] * 1000 >= lam for b in OKB}
    nall = [int(P[b].sum()) for b in OKB]; own = [float(P[b][CM[SRC[b][1]]].mean()) for b in OKB]
    say("(2a) lambda %d" % lam, "froglets with the species: median %d, min %d, max %d of %d" % (np.median(nall), min(nall), max(nall), len(ANI)),
        "MAGs present in >= half of own-cohort froglets: %d of %d" % (sum(v >= 0.5 for v in own), len(OKB)))
    for nm, key in (("EU share of MAG", "eu"), ("GU share of MAG", "gu")):
        v = [int(J[b][key]) / int(J[b]["st"]) for b in OKB]; r1 = spearmanr(v, nall); r2 = spearmanr(v, own)
        say("", nm, "vs froglets with the species: rho %.3f, p %.2g" % (r1[0], r1[1]),
            "vs fraction of own-cohort froglets: rho %.3f, p %.2g" % (r2[0], r2[1]), "n %d" % len(OKB))
nA = len(ANI)
for lam, near in ((10, False), (30, False), (10, True)):
    T = collections.defaultdict(lambda: np.zeros((nA, 4))); Z = collections.defaultdict(lambda: np.zeros((nA, 4))); PF = np.zeros(4)
    SC = {c: [0, 0, 0] for c in CL}
    for b in OKB:
        js = sj[SRC[b][0]]; d = DEP[b].copy(); d[ai[SRC[b][0].split(".", 1)[0]]] = 0.0
        for ci, c in enumerate(CL):
            ix = np.array(BY[b][c], dtype=int)
            if not len(ix): continue
            ev = DSRC[b] * LV[ix] >= lam; det = ev & (M[ix, js] >= 1)
            if near:
                q = M[ix, js] / LV[ix] / DSRC[b] if DSRC[b] > 0 else np.zeros(len(ix)); det = det & (q >= 1 / 3) & (q <= 3)
            SC[c][0] += len(ix); SC[c][1] += int(ev.sum()); SC[c][2] += int(det.sum()); ix = ix[det]
            if not len(ix): continue
            X = LV[ix, None] * d[None, :]; t = X >= lam; z = t & (MA[ix] == 0); eb = np.digitize(X, [3 * lam, 10 * lam])
            for e in range(3):
                mk = t & (eb == e); T[(b, e)][:, ci] += mk.sum(0); Z[(b, e)][:, ci] += (z & mk).sum(0)
            PF[ci] += float(np.exp(-X[t]).sum())
    tag = "(2b) lambda %d%s" % (lam, ", source depth within 3-fold of the species" if near else "")
    say(tag, "class", "placed reps", "expected >= lambda in the source sample", "kept (detected there)", "testable rep x froglet pairs", "undetected",
        "% undetected", "Poisson floor %", "EU % in the matched strata", "class % standardized to the EU mix", "% of EU pairs in matched strata")
    TE = sum(v[:, 0].sum() for v in T.values())
    def match(ci, keys):
        w = ez = sz = 0.0
        for s in keys:
            k = (T[s][:, ci] >= 20) & (T[s][:, 0] > 0)
            w += T[s][k, 0].sum(); ez += Z[s][k, 0].sum(); sz += (T[s][k, 0] * Z[s][k, ci] / T[s][k, ci]).sum()
        return w, ez, sz
    for ci, c in enumerate(CL):
        tt = sum(v[:, ci].sum() for v in T.values()); zz = sum(v[:, ci].sum() for v in Z.values()); w, ez, sz = match(ci, list(T))
        mt = ("-", "-", "-") if ci == 0 else (("%.3f" % (100 * ez / w), "%.3f" % (100 * sz / w), "%.1f" % (100 * w / TE)) if w else ("NA", "NA", "0.0"))
        say("", c, SC[c][0], SC[c][1], SC[c][2], int(tt), int(zz), "%.3f" % (100 * zz / tt) if tt else "NA", "%.4f" % (100 * PF[ci] / tt) if tt else "NA", *mt)
    for ci, c in ((1, "GU"), (3, "K")):
        gt = lt = eq = 0; ve = []; vk = []
        for b in OKB:
            w, ez, sz = match(ci, [(b, e) for e in range(3) if (b, e) in T])
            if w < 100: continue
            ve.append(100 * ez / w); vk.append(100 * sz / w); gt += ez > sz; lt += ez < sz; eq += ez == sz
        gt, lt, eq = int(gt), int(lt), int(eq); n = gt + lt; p = min(1.0, 2 * sum(math.comb(n, k) for k in range(min(gt, lt) + 1)) / 2 ** n) if n else float("nan")
        say(tag + ", per MAG", "EU vs " + c, "MAGs with >= 100 matched EU pairs: %d" % len(ve), "EU higher %d, lower %d, equal %d" % (gt, lt, eq),
            "sign test p %.2g" % p, "median EU %% %.3f" % np.median(ve) if ve else "NA", ("median " + c + " %% %.3f") % np.median(vk) if vk else "NA")
out.close(); os.replace(TMP, OUT)
