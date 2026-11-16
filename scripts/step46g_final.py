# Step 46g: final consolidated run of the within-species detection test. Rules of Step 46f joined with the splits of
# Step 46e. Reads at >= 95% identity (results/step34r/matrix_c_id95_n88.tsv.gz); strict_final reps placed in exactly one
# representative MAG; MAGs with >= 100 placed K reps; all samples of a froglet summed.
# Markers and test sets (Step 46f): each MAG's K reps are split at random (seed 46, the split of Step 46f). Half A gives
#   species depth per froglet (median reads / CDS length) and the strain bin of each (MAG, froglet) cell: the share of
#   binning markers (half-A reps with expected reads >= lambda in the MAG's source sample and depth there within 3-fold of
#   the species depth) that have 0 reads in the froglet, in cells with >= 30 markers at expected reads >= lambda. Half B is
#   the K test set. Test reps: expected reads >= lambda and >= 1 read in the source sample; testable in another froglet at
#   expected reads >= lambda; undetected = 0 reads. The depth-consistent setting keeps test reps with source depth within
#   3-fold of the species depth.
# Compartment of a rep in its MAG (geNomad, Step 45c): each member gene is virus (midpoint in a virus contig or provirus
#   interval), else plasmid (plasmid contig), else other; a rep whose member genes disagree is mixed.
# Relation of the froglet to the MAG's source froglet (Step 46e): same egg mass and tank; same egg mass, other tank; same
#   cohort, other egg mass; other cohort. WF22 tank = egg mass. Tanks are not replicates and cohort = year = sequencing
#   run, so (S) is descriptive.
# GU, KWP and K half B are standardized to the EU mix over the strata named in each row (>= 20 pairs of the class per
#   stratum). Rows matched on MAG, froglet and expected-read bin repeat Step 46f as a check. Cells are binned on K genes,
#   so K is low in the < 1% bin by construction. Undetected is not absence. Descriptive.
# Tables: (A0) placed reps by compartment; (C) class by strain-bin group and compartment; (S) strain bins by relation;
#   (R) EU and K by relation within strain-bin group; (M) how many MAGs hold the EU misses.
# Outputs results/step46/step46g_final.txt and results/step46/step46g_per_mag.tsv (lambda 10, standard rule; one row per
#   MAG: all columns of results/step45/reps.tsv, then cells and pairs by strain-bin group). Written as .part, renamed on
#   success.
import os, gzip, csv, math, random, collections
import numpy as np
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step45/"; O = R + "step46/"
OUT = O + "step46g_final.txt"; PMF = O + "step46g_per_mag.tsv"; MAT = R + "step34r/matrix_c_id95_n88.tsv.gz"
FAI = R + "step34r/LsPS_CDS_95_supported.fasta.fai"; NEW = W + "/catalog/by_assembly_new"
OLD = "/bigdata/stajichlab/shared/projects/Herptile/Metagenome/Fecal/Proteins/by_assembly"
S45 = D + "genomad/reps_contigs_summary/reps_contigs_"; TK = W + "/metadata/wf23_wf24_sequenced_metadata.tsv"
os.makedirs(O, exist_ok=True)
for p in (OUT, PMF):
    if os.path.exists(p): raise SystemExit("REFUSING: " + p + " exists")
for p in (MAT, FAI, TK, D + "reps.tsv", S45 + "virus_summary.tsv", S45 + "plasmid_summary.tsv", R + "clusters_95_n88.tsv"):
    if not os.path.exists(p): raise SystemExit("ABORT: missing " + p)
with gzip.open(MAT, "rt") as fh: stems = next(fh).rstrip("\n").split("\t")[1:]
sj = {s: j for j, s in enumerate(stems)}; an = [s.split(".", 1)[0] for s in stems]
ANI = sorted(set(an)); ai = {a: i for i, a in enumerate(ANI)}; nA = len(ANI)
meta = {x["stem"]: x for x in csv.DictReader(open(W + "/metadata/samples_88_treatment.tsv"), delimiter="\t")}
tank = {x["animal"]: x["tank"] for x in csv.DictReader(open(TK), delimiter="\t")}; GA = {}
for s, a in zip(stems, an):
    if s not in meta: raise SystemExit("ABORT: sample missing from metadata: " + s)
    c = meta[s]["cohort"]; e = meta[s]["egg_mass_cohort"]
    if c != "WF22" and a not in tank: raise SystemExit("ABORT: no tank for " + a)
    GA[a] = (c, e, e if c == "WF22" else c + "_" + tank[a])
def rel(a, b):
    x, y = GA[a], GA[b]
    return 3 if x[0] != y[0] else 2 if x[1] != y[1] else 1 if x[2] != y[2] else 0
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
    b = PL[r]; ks = set()
    for s, g in MEM[r]:
        c = g.rsplit("_", 1)[0]
        ks.add(1 if (b, c) in VW or any(a <= MID[(s, g)] <= z for a, z in VR.get((b, c), ())) else 2 if (b, c) in PC else 0)
    return ks.pop() if len(ks) == 1 else 3
NEED = sorted(PL); IDX = {r: i for i, r in enumerate(NEED)}; CPV = np.array([comp(r) for r in NEED]); LEN = {}
with open(FAI) as fh:
    for l in fh:
        f = l.split("\t")
        if f[0] in IDX: LEN[f[0]] = int(f[1])
if len(LEN) != len(NEED): raise SystemExit("ABORT: CDS length missing for %d reps" % (len(NEED) - len(LEN)))
LV = np.array([LEN[r] for r in NEED], dtype=np.float32)
with gzip.open(MAT, "rt") as fh:
    next(fh); M = np.zeros((len(NEED), len(stems)), dtype=np.float32); seen = 0
    for l in fh:
        r, rest = l.split("\t", 1); i = IDX.get(r)
        if i is None: continue
        M[i] = np.array(rest.rstrip("\n").split("\t"), dtype=np.float32); seen += 1
if seen != len(NEED): raise SystemExit("ABORT: %d reps missing from the c_id95 matrix" % (len(NEED) - seen))
A = np.zeros((len(stems), nA), dtype=np.float32)
for j, a in enumerate(an): A[j, ai[a]] = 1
MA = M @ A
CL = ("EU", "GU", "KWP", "K"); CN = ("other", "virus", "plasmid", "mixed"); BY = collections.defaultdict(lambda: {c: [] for c in CL})
for r, b in PL.items():
    if CLS[r] in BY[b]: BY[b][CLS[r]].append(IDX[r])
SRC = {r["bin"]: r["stem"] for r in REPS}; SA = {b: s.split(".", 1)[0] for b, s in SRC.items()}
OKB = [b for b in sorted(BY) if len(BY[b]["K"]) >= 100 and SRC[b] in sj]
rnd = random.Random(46); KA = {}; KB = {}
for b in OKB:
    k = sorted(BY[b]["K"]); rnd.shuffle(k); KA[b] = np.array(k[:len(k) // 2]); KB[b] = np.array(k[len(k) // 2:])
RN = ("same egg mass and tank", "same egg mass, other tank", "same cohort, other egg mass", "other cohort")
RELV = {b: np.array([-1 if a == SA[b] else rel(a, SA[b]) for a in ANI]) for b in OKB}
say("samples", len(stems), "froglets", nA, "MAGs with >= 100 placed K reps", len(OKB), "of", len(REPS),
    "| marker reps (half A) %d, K test reps (half B) %d" % (sum(len(KA[b]) for b in OKB), sum(len(KB[b]) for b in OKB)))
say("(A0) class", "placed reps", *CN, *["% " + c for c in CN[1:]])
for c in CL:
    ix = np.concatenate([np.array(BY[b][c], dtype=int) for b in OKB]); n = np.bincount(CPV[ix], minlength=4)
    say("", c, len(ix), *n, *["%.2f" % (100 * v / len(ix)) for v in n[1:]])
def sign(pairs):
    gt = sum(1 for a, b in pairs if b > a); lt = sum(1 for a, b in pairs if b < a); n = gt + lt
    p = min(1.0, 2 * sum(math.comb(n, k) for k in range(min(gt, lt) + 1)) / 2 ** n) if n else float("nan")
    md = lambda v: "%.3f" % np.median(v) if v else "NA"
    return ("MAGs %d" % len(pairs), "second higher %d, second lower %d, equal %d" % (gt, lt, len(pairs) - n), "sign test p %.2g" % p,
            "medians % " + md([100 * a for a, b in pairs]) + " and " + md([100 * b for a, b in pairs]))
pc = lambda a, b: "%.3f" % (100 * a / b) if b else "NA"
def tab(): return collections.defaultdict(lambda: np.zeros((nA, 4)))
GRP = (("all binned cells", (0, 1, 2, 3)), ("markers missed < 1%", (0,)), ("markers missed 1 to 20%", (1, 2)), ("markers missed >= 20%", (3,)))
HD = ("cells", "strata", "class", "testable rep x froglet pairs", "undetected", "% undetected", "EU % in the matched strata",
      "class % standardized to the EU mix", "% of EU pairs matched")
for lam, dc in ((10, 0), (10, 1), (30, 0)):
    nm = "lambda %d, %s" % (lam, "test reps with source depth within 3-fold" if dc else "standard rule")
    T = tab(); Z = tab(); BINV = {}; HA = {}
    for b in OKB:
        js = sj[SRC[b]]; ka = KA[b]; d = np.median(MA[ka] / LV[ka, None], axis=0); ds = float(np.median(M[ka, js] / LV[ka]))
        d[ai[SA[b]]] = 0.0
        ra = M[ka, js] / LV[ka]; km = ka[(ds * LV[ka] >= lam) & (ra >= ds / 3) & (ra <= 3 * ds)]
        ta = LV[km, None] * d[None, :] >= lam; nt = ta.sum(0); za = (ta & (MA[km] == 0)).sum(0); HA[b] = np.stack([nt, za], axis=1)
        BINV[b] = np.where(nt >= 30, np.digitize(za / np.maximum(nt, 1), [0.01, 0.05, 0.20]), -1)
        for ci, c in enumerate(CL):
            ix = KB[b] if c == "K" else np.array(BY[b][c], dtype=int)
            if not len(ix): continue
            ok = (ds * LV[ix] >= lam) & (M[ix, js] >= 1); r = M[ix, js] / LV[ix]
            ix = ix[ok & (r >= ds / 3) & (r <= 3 * ds)] if dc else ix[ok]
            for g in range(4):
                iy = ix[CPV[ix] == g]
                if not len(iy): continue
                X = LV[iy, None] * d[None, :]; t = X >= lam; z = t & (MA[iy] == 0); eb = np.digitize(X, [3 * lam, 10 * lam])
                for e in range(3):
                    mk = t & (eb == e); T[(b, e, g)][:, ci] += mk.sum(0); Z[(b, e, g)][:, ci] += (z & mk).sum(0)
    T2 = tab(); Z2 = tab()
    for s in list(T): T2[s[:2]] += T[s]; Z2[s[:2]] += Z[s]
    def mask(rvs, rv=None):
        return {b: np.isin(BINV[b], rvs) & ((RELV[b] == rv) if rv is not None else True) for b in OKB}
    def crude(XX, ci, keys, mk):
        return sum(XX[s][mk[s[0]], ci].sum() for s in keys)
    def match(TT, ZZ, ci, keys, mk):
        w = ez = sz = 0.0
        for s in keys:
            k = (TT[s][:, ci] >= 20) & (TT[s][:, 0] > 0) & mk[s[0]]
            w += TT[s][k, 0].sum(); ez += ZZ[s][k, 0].sum(); sz += (TT[s][k, 0] * ZZ[s][k, ci] / TT[s][k, ci]).sum()
        return w, ez, sz
    def rows(gl, mk, lab, TT, ZZ, keys):
        nc = sum(int(mk[b].sum()) for b in OKB); te = crude(TT, 0, keys, mk)
        for ci, c in enumerate(CL):
            t = crude(TT, ci, keys, mk); z = crude(ZZ, ci, keys, mk); w, ez, sz = match(TT, ZZ, ci, keys, mk)
            mt = ("-", "-", "-") if ci == 0 else ((pc(ez, w), pc(sz, w), "%.1f" % (100 * w / te)) if w and te else ("NA", "NA", "0.0"))
            say(gl, nc, lab, "K (half B)" if c == "K" else c, int(t), int(z), pc(z, t), *mt)
    MK = [mask(rvs) for gl, rvs in GRP]; main = not dc and lam == 10
    say("(C) " + nm, *HD)
    rows(GRP[0][0], MK[0], "all compartments; matched on MAG, froglet, expected-read bin (Step 46f)", T2, Z2, list(T2))
    for gi in range(4 if main else 3):
        rows(GRP[gi][0], MK[gi], "all compartments; matched on MAG, froglet, expected-read bin, compartment", T, Z, list(T))
        for g in ((0, 1, 2, 3) if main and gi == 0 else (0, 1, 2) if main else (0,)):
            keys = [s for s in T if s[2] == g]
            if crude(T, 0, keys, MK[0]): rows(GRP[gi][0], MK[gi], CN[g] + "; matched on MAG, froglet, expected-read bin", T, Z, keys)
    for gi in range(3):
        for lab, gs in (("all compartments", (0, 1, 2, 3)), ("other", (0,))):
            pr = []
            for b in OKB:
                w, ez, sz = match(T, Z, 3, [(b, e, g) for e in range(3) for g in gs if (b, e, g) in T], MK[gi])
                if w >= 100: pr.append((sz / w, ez / w))
            say("(C) " + nm + ", per MAG, matched K (half B) then EU", GRP[gi][0], lab, *sign(pr))
    if dc: continue
    say("(S) lambda %d" % lam, "relation of the froglet to the MAG's source froglet", "MAG x froglet pairs", "binned cells", "% binned",
        "cells < 1%", "cells 1 to 5%", "cells 5 to 20%", "cells >= 20%", "% of binned cells < 1%", "% of binning markers undetected")
    for rv in range(4):
        n = np.zeros(4, int); tot = 0; h = np.zeros(2)
        for b in OKB:
            k = RELV[b] == rv; tot += int(k.sum()); n += np.bincount(BINV[b][k & (BINV[b] >= 0)], minlength=4); h += HA[b][k & (BINV[b] >= 0)].sum(0)
        say("", RN[rv], tot, int(n.sum()), pc(n.sum(), tot), *n, pc(n[0], n.sum()), pc(h[1], h[0]))
    for lab, r1, r2 in (("same tank, then other tank (same egg mass)", (0,), (1,)), ("same egg mass, then other egg mass (same cohort)", (0, 1), (2,)),
                        ("same cohort, then other cohort", (0, 1, 2), (3,))):
        pr = []
        for b in OKB:
            k1 = np.isin(RELV[b], r1) & (BINV[b] >= 0); k2 = np.isin(RELV[b], r2) & (BINV[b] >= 0)
            if k1.sum() >= 3 and k2.sum() >= 3: pr.append(((BINV[b][k1] == 0).mean(), (BINV[b][k2] == 0).mean()))
        say("(S) lambda %d, per MAG, share of binned cells with < 1%% of markers missed" % lam, lab, *sign(pr))
    if lam != 10: continue
    say("(R) lambda 10, standard rule", "relation of the froglet to the MAG's source froglet", "cells", "EU pairs", "EU undetected", "EU %",
        "K (half B) pairs", "K undetected", "K %", "EU % in the matched strata", "K % standardized to the EU mix")
    for gl, rvs in GRP:
        for rv in range(4):
            mk = mask(rvs, rv); v = [crude(X, ci, list(T), mk) for ci in (0, 3) for X in (T, Z)]; w, ez, sz = match(T, Z, 3, list(T), mk)
            say(gl, RN[rv], sum(int(mk[b].sum()) for b in OKB), int(v[0]), int(v[1]), pc(v[1], v[0]), int(v[2]), int(v[3]), pc(v[3], v[2]), pc(ez, w), pc(sz, w))
    pm = open(PMF + ".part", "w"); cols = [c for c in REPS[0] if c]; GK = ("all", "lt1", "1to20", "ge20"); eu = []
    pm.write("\t".join(cols + ["cells_" + g for g in GK] + ["%s_%s_%s" % (c, g, v) for c in ("EU", "GU", "KWP", "KhalfB") for g in GK for v in ("pairs", "undetected")]) + "\n")
    for r in REPS:
        b = r["bin"]
        if b not in BINV: continue
        keys = [s for s in T if s[0] == b]; v = [int(mk[b].sum()) for mk in MK]
        for ci in range(4):
            for mk in MK: v += [int(crude(T, ci, keys, mk)), int(crude(Z, ci, keys, mk))]
        pm.write("\t".join([r[c] or "" for c in cols] + [str(x) for x in v]) + "\n"); eu.append(v[5])
    pm.close(); eu = sorted(eu, reverse=True); cs = np.cumsum(eu); tot = int(cs[-1])
    say("(M) lambda 10, standard rule, all binned cells", "EU undetected pairs %d" % tot, "MAGs with >= 1: %d of %d" % (sum(1 for x in eu if x), len(eu)),
        "MAGs holding half: %d" % (int(np.searchsorted(cs, 0.5 * tot)) + 1), "MAGs holding 80%%: %d" % (int(np.searchsorted(cs, 0.8 * tot)) + 1))
out.close(); os.replace(PMF + ".part", PMF); os.replace(TMP, OUT)
