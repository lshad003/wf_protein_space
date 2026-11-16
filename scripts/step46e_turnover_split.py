# Step 46e: where does within-species gene turnover (Step 46d) sit? Same test as Step 46d part (2b): strict_final reps placed
# in exactly one representative MAG, reads at >= 95% identity (results/step34r/matrix_c_id95_n88.tsv.gz), species depth =
# median over the MAG's K reps of reads / CDS length (MAGs with >= 50 K reps), rep kept if detected in the MAG's source
# sample, testable in another froglet if expected reads >= lambda, undetected = 0 reads. Two splits.
# (A) Genomic compartment of the rep in its MAG, from geNomad on the 416 MAGs (Step 45c): virus (a member gene's midpoint
#     lies in a virus contig or provirus interval, as Step 45d), else plasmid (plasmid contig), else other. Also gives the
#     share of placed reps per compartment by class over whole MAGs (Step 37h covered EU-carrying contigs only).
# (B) Relation of the froglet to the MAG's source froglet: same egg mass and tank; same egg mass, other tank (WF23 EM3,
#     WF24 EM4; metadata/wf23_wf24_sequenced_metadata.tsv); same cohort, other egg mass; other cohort. WF22 tank = egg mass.
# GU, KWP and K are standardized to the EU mix over the strata named in each row (>= 20 pairs of the class per stratum).
# The first rows repeat Step 46d (MAG, froglet, expected-read bin) as a check; expected-read bins are merged elsewhere
# because the Poisson floor is negligible. Cohort = year = sequencing run, so the other-cohort level is descriptive.
# lambda 10 and 30. Descriptive.
# Output results/step46/step46e_turnover_split.txt (written as .part, renamed on success).
import os, gzip, csv, math, collections
import numpy as np
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step45/"; O = R + "step46/"
OUT = O + "step46e_turnover_split.txt"; MAT = R + "step34r/matrix_c_id95_n88.tsv.gz"; FAI = R + "step34r/LsPS_CDS_95_supported.fasta.fai"
NEW = W + "/catalog/by_assembly_new"; OLD = "/bigdata/stajichlab/shared/projects/Herptile/Metagenome/Fecal/Proteins/by_assembly"
S45 = D + "genomad/reps_contigs_summary/reps_contigs_"; TK = W + "/metadata/wf23_wf24_sequenced_metadata.tsv"
os.makedirs(O, exist_ok=True)
if os.path.exists(OUT): raise SystemExit("REFUSING: " + OUT + " exists")
for p in (MAT, FAI, TK, D + "reps.tsv", S45 + "virus_summary.tsv", S45 + "plasmid_summary.tsv", R + "clusters_95_n88.tsv"):
    if not os.path.exists(p): raise SystemExit("ABORT: missing " + p)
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
INB = collections.defaultdict(set); MEM = collections.defaultdict(list)
with open(R + "clusters_95_n88.tsv") as fh:
    for l in fh:
        r, m = l.rstrip("\n").split("\t")
        if r not in CLS: continue
        s, g = m.split("__", 1); b = CT.get((s, g.rsplit("_", 1)[0]))
        if b is not None: INB[r].add(b); MEM[r].append((s, g))
PL = {r: next(iter(bs)) for r, bs in INB.items() if len(bs) == 1}
VW = set(); VR = collections.defaultdict(list); PC = set()
for r in csv.DictReader(open(S45 + "virus_summary.tsv"), delimiter="\t"):
    b, c = r["seq_name"].split("|")[0].split("__", 1)
    if r["coordinates"] in ("NA", ""): VW.add((b, c))
    else: VR[(b, c)].append(tuple(map(int, r["coordinates"].split("-"))))
for r in csv.DictReader(open(S45 + "plasmid_summary.tsv"), delimiter="\t"): PC.add(tuple(r["seq_name"].split("__", 1)))
need = collections.defaultdict(set)
for r in PL:
    for s, g in MEM[r]: need[s].add(g)
MID = {}
for s in sorted(need):
    p = NEW + "/" + s + ".aa.fa.gz"
    if not os.path.exists(p): p = OLD + "/" + s + ".aa.fa.gz"
    with gzip.open(p, "rt") as fh:
        for l in fh:
            if l[0] != ">": continue
            f = l[1:].split(" # "); g = f[0].strip()
            if g in need[s]: MID[(s, g)] = (int(f[1]) + int(f[2])) / 2
miss = sum(1 for s in need for g in need[s] if (s, g) not in MID)
if miss: raise SystemExit("ABORT: %d member genes not found in the Prodigal files" % miss)
def comp(r):
    b = PL[r]; k = 0
    for s, g in MEM[r]:
        c = g.rsplit("_", 1)[0]
        if (b, c) in VW or any(a <= MID[(s, g)] <= z for a, z in VR.get((b, c), ())): return 1
        if (b, c) in PC: k = 2
    return k
NEED = sorted(PL); IDX = {r: i for i, r in enumerate(NEED)}; CPV = np.array([comp(r) for r in NEED]); LEN = {}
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
ANI = sorted(set(an)); ai = {a: i for i, a in enumerate(ANI)}; nA = len(ANI)
A = np.zeros((len(stems), nA), dtype=np.float32)
for j, a in enumerate(an): A[j, ai[a]] = 1
MA = M @ A
meta = {x["stem"]: x for x in csv.DictReader(open(W + "/metadata/samples_88_treatment.tsv"), delimiter="\t")}
tank = {x["animal"]: x["tank"] for x in csv.DictReader(open(TK), delimiter="\t")}; GA = {}
for s, a in zip(stems, an):
    c = meta[s]["cohort"]; e = meta[s]["egg_mass_cohort"]
    if c != "WF22" and a not in tank: raise SystemExit("ABORT: no tank for " + a)
    GA[a] = (c, e, e if c == "WF22" else c + "_" + tank[a])
def rel(a, b):
    x, y = GA[a], GA[b]
    return 3 if x[0] != y[0] else 2 if x[1] != y[1] else 1 if x[2] != y[2] else 0
CL = ("EU", "GU", "KWP", "K"); CN = ("other", "virus", "plasmid"); BY = collections.defaultdict(lambda: {c: [] for c in CL})
for r, b in PL.items():
    if CLS[r] in BY[b]: BY[b][CLS[r]].append(IDX[r])
SRC = {r["bin"]: r["stem"] for r in REPS}
OKB = [b for b in sorted(BY) if len(BY[b]["K"]) >= 50 and SRC[b] in sj]
RN = ("same egg mass and tank", "same egg mass, other tank", "same cohort, other egg mass", "other cohort")
RELV = {b: np.array([-1 if a == SRC[b].split(".", 1)[0] else rel(a, SRC[b].split(".", 1)[0]) for a in ANI]) for b in OKB}
say("samples", len(stems), "froglets", nA, "MAGs", len(OKB), "| froglet x MAG relations:", *["%s %d" % (RN[k], sum(int((RELV[b] == k).sum()) for b in OKB)) for k in range(4)])
say("(A0) class", "placed reps", "other", "virus", "plasmid", "% virus", "% plasmid")
for c in CL:
    ix = np.concatenate([np.array(BY[b][c], dtype=int) for b in OKB]); n = np.bincount(CPV[ix], minlength=3)
    say("", c, len(ix), n[0], n[1], n[2], "%.2f" % (100 * n[1] / len(ix)), "%.2f" % (100 * n[2] / len(ix)))
def sign(pairs):
    gt = sum(1 for a, b in pairs if b > a); lt = sum(1 for a, b in pairs if b < a); n = gt + lt
    p = min(1.0, 2 * sum(math.comb(n, k) for k in range(min(gt, lt) + 1)) / 2 ** n) if n else float("nan")
    md = lambda v: "%.3f" % np.median(v) if v else "NA"
    return ("MAGs %d" % len(pairs), "second higher %d, second lower %d, equal %d" % (gt, lt, len(pairs) - n), "sign test p %.2g" % p,
            "medians % " + md([100 * a for a, b in pairs]) + " and " + md([100 * b for a, b in pairs]))
def match(TT, ZZ, ci, keys, rv=None):
    w = ez = sz = 0.0
    for s in keys:
        k = (TT[s][:, ci] >= 20) & (TT[s][:, 0] > 0)
        if rv is not None: k = k & (RELV[s[0]] == rv)
        w += TT[s][k, 0].sum(); ez += ZZ[s][k, 0].sum(); sz += (TT[s][k, 0] * ZZ[s][k, ci] / TT[s][k, ci]).sum()
    return w, ez, sz
def crude(TT, ZZ, ci, keys, rvs=None):
    t = z = 0.0
    for s in keys:
        k = np.ones(nA, bool) if rvs is None else np.isin(RELV[s[0]], rvs)
        t += TT[s][k, ci].sum(); z += ZZ[s][k, ci].sum()
    return t, z
def row(TT, ZZ, ci, keys, rv=None):
    rvs = None if rv is None else (rv,); t, z = crude(TT, ZZ, ci, keys, rvs); te = crude(TT, ZZ, 0, keys, rvs)[0]; w, ez, sz = match(TT, ZZ, ci, keys, rv)
    mt = ("-", "-", "-") if ci == 0 else (("%.3f" % (100 * ez / w), "%.3f" % (100 * sz / w), "%.1f" % (100 * w / te)) if w else ("NA", "NA", "0.0"))
    return (int(t), "%.3f" % (100 * z / t) if t else "NA") + mt
HD = ("class", "testable rep x froglet pairs", "% undetected", "EU % in the matched strata", "class % standardized to the EU mix", "% of EU pairs matched")
def tab(): return collections.defaultdict(lambda: np.zeros((nA, 4)))
for lam in (10, 30):
    T = tab(); Z = tab()
    for b in OKB:
        js = sj[SRC[b]]; k = np.array(BY[b]["K"]); d = np.median(MA[k] / LV[k, None], axis=0); ds = float(np.median(M[k, js] / LV[k]))
        d[ai[SRC[b].split(".", 1)[0]]] = 0.0
        for ci, c in enumerate(CL):
            ix = np.array(BY[b][c], dtype=int)
            if not len(ix): continue
            ix = ix[(ds * LV[ix] >= lam) & (M[ix, js] >= 1)]
            for g in range(3):
                iy = ix[CPV[ix] == g]
                if not len(iy): continue
                X = LV[iy, None] * d[None, :]; t = X >= lam; z = t & (MA[iy] == 0); eb = np.digitize(X, [3 * lam, 10 * lam])
                for e in range(3):
                    mk = t & (eb == e); T[(b, e, g)][:, ci] += mk.sum(0); Z[(b, e, g)][:, ci] += (z & mk).sum(0)
    T2 = tab(); Z2 = tab(); T3 = tab(); Z3 = tab(); T4 = tab(); Z4 = tab()
    for s in list(T):
        b, e, g = s; T2[(b, e)] += T[s]; Z2[(b, e)] += Z[s]; T3[(b, g)] += T[s]; Z3[(b, g)] += Z[s]; T4[(b,)] += T[s]; Z4[(b,)] += Z[s]
    say("(A) lambda %d" % lam, "strata", *HD)
    for nm, TT, ZZ in (("MAG, froglet, expected-read bin (Step 46d)", T2, Z2), ("MAG, froglet", T4, Z4), ("MAG, froglet, compartment", T3, Z3)):
        for ci, c in enumerate(CL): say("", "all reps; matched on " + nm, c, *row(TT, ZZ, ci, list(TT)))
    for g in range(3):
        for ci, c in enumerate(CL): say("", CN[g] + "; matched on MAG, froglet", c, *row(T3, Z3, ci, [s for s in T3 if s[1] == g]))
    pr = []
    for b in OKB:
        w, ez, sz = match(T3, Z3, 3, [(b, 0)] if (b, 0) in T3 else [])
        if w >= 100: pr.append((sz / w, ez / w))
    say("(A) lambda %d, per MAG, compartment other" % lam, "matched K, then EU", *sign(pr))
    say("(B) lambda %d" % lam, "froglet vs the MAG's source froglet; matched on MAG, froglet", *HD)
    for rv in range(4):
        for ci, c in enumerate(CL): say("", RN[rv], c, *row(T4, Z4, ci, list(T4), rv))
    for nm, r1, r2 in (("same tank, then other tank (same egg mass)", (0,), (1,)), ("same egg mass, then other egg mass (same cohort)", (0, 1), (2,)),
                       ("same cohort, then other cohort", (0, 1, 2), (3,))):
        for ci in (0, 3):
            pr = []; mn = 500 if ci == 3 else 50
            for b in OKB:
                t1, z1 = crude(T4, Z4, ci, [(b,)], r1); t2, z2 = crude(T4, Z4, ci, [(b,)], r2)
                if t1 >= mn and t2 >= mn: pr.append((z1 / t1, z2 / t2))
            say("(B) lambda %d, per MAG, %s reps" % (lam, CL[ci]), nm, *sign(pr))
out.close(); os.replace(TMP, OUT)
