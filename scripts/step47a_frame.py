# Step 47a: frame and queries for the genome-based check of Step 46g. Question: when a gene of a MAG gets no reads in a
# froglet that carries the species, is the gene assembled there anyway, is a diverged homolog assembled, or is nothing?
# Frame: the Step 46g pairs at lambda 10, standard rule (strict_final reps placed in exactly one representative MAG; MAGs
#   with >= 100 placed K reps; K split by seed 46 into binning markers and the half-B test set; rep x froglet pairs with
#   expected reads >= 10 in cells with >= 30 testable markers; undetected = 0 reads at >= 95% identity). The EU totals must
#   equal Step 46g or the script aborts.
# Assembly fact 1, no search needed: is a member of the rep's 95% cluster (results/clusters_95_n88.tsv) assembled in any
#   sample of the froglet, and where: on a MAG of the same dRep species cluster (results/step38/step38a_clusters.tsv,
#   contigs from results/step38/genomes), on another MAG, or on an unbinned contig (several members: in that order).
#   An undetected pair with the cluster assembled is a gene that is present but recruits no reads at >= 95% identity.
# Queries for Step 47b: every undetected pair, and a random sample of detected pairs (10% of EU, GU and KWP, 2% of K half
#   B; numpy RandomState 47) as the background for close paralogs. One protein FASTA per froglet in results/step47/q;
#   targets (the froglet's per-assembly protein files) listed in results/step47/targets.tsv.
# Outputs results/step47/step47a_frame.txt and results/step47/pairs_searched.tsv.gz (marker_bin 0 to 3: < 1%, 1 to 5%,
#   5 to 20%, >= 20% of K markers missed; expected_bin 0 to 2: 10 to 30, 30 to 100, >= 100 expected reads;
#   cluster_assembled 0 no, 1 MAG of the same species cluster, 2 other MAG, 3 unbinned contig) and
#   results/step47/step47a_counts.tsv.gz (every pair of the frame, counted per MAG, class, marker_bin, expected_bin, read
#   status and cluster_assembled: the recovery control for Step 47c, where "not assembled" is non-recovery, not absence).
#   Nothing is written unless the frame reproduces Step 46g and every query protein is found. Descriptive.
import os, gzip, csv, random, collections
import numpy as np
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step45/"; O = R + "step47/"
MAT = R + "step34r/matrix_c_id95_n88.tsv.gz"; FAI = R + "step34r/LsPS_CDS_95_supported.fasta.fai"
CLU = R + "step38/step38a_clusters.tsv"; GEN = R + "step38/genomes/"; NEW = W + "/catalog/by_assembly_new"
OLD = "/bigdata/stajichlab/shared/projects/Herptile/Metagenome/Fecal/Proteins/by_assembly"
EXP = (119719, 10786); LAM = 10; PCT = {"EU": 0.10, "GU": 0.10, "KWP": 0.10, "K": 0.02}
if os.path.exists(O): raise SystemExit("REFUSING: " + O + " exists")
for p in (MAT, FAI, CLU, D + "reps.tsv", R + "clusters_95_n88.tsv"):
    if not os.path.exists(p): raise SystemExit("ABORT: missing " + p)
with gzip.open(MAT, "rt") as fh: stems = next(fh).rstrip("\n").split("\t")[1:]
sj = {s: j for j, s in enumerate(stems)}; an = [s.split(".", 1)[0] for s in stems]
ANI = sorted(set(an)); ai = {a: i for i, a in enumerate(ANI)}; nA = len(ANI); SF = {s: ai[a] for s, a in zip(stems, an)}
def prot(s):
    p = NEW + "/" + s + ".aa.fa.gz"
    return p if os.path.exists(p) else OLD + "/" + s + ".aa.fa.gz"
for s in stems:
    if not os.path.exists(prot(s)): raise SystemExit("ABORT: no protein file for " + s)
NP = [sum(1 for s in stems if os.path.exists(x + "/" + s + ".aa.fa.gz")) for x in (NEW, OLD)]
CLS = {}
with open(R + "step34a_rep_origin_v2_final.tsv") as fh:
    h = next(fh).rstrip("\n").split("\t"); ic, ifn = h.index("class4"), h.index("strict_final")
    for l in fh:
        f = l.rstrip("\n").split("\t")
        if f[ifn] == "1": CLS[f[0]] = f[ic]
if sum(1 for v in CLS.values() if v == "EU") != 41114: raise SystemExit("ABORT: expected 41,114 strict_final EU")
REPS = list(csv.DictReader(open(D + "reps.tsv"), delimiter="\t")); CT = {}; SC = {}; CTA = {}; NM = 0
def contigs(p):
    with open(p, "rb") as fh: return [x.split(None, 1)[0].decode() for x in fh.read().split(b">")[1:]]
for r in csv.DictReader(open(CLU), delimiter="\t"):
    SC[r["bin"]] = r["species_cluster"]
    if r["stem"] in sj:
        NM += 1
        for c in contigs(GEN + r["genome"]): CTA[(r["stem"], c)] = r["bin"]
for r in REPS:
    if r["bin"] not in SC: raise SystemExit("ABORT: representative " + r["bin"] + " is not in " + CLU)
    for c in contigs(GEN + r["bin"] + ".fa"): CT[(r["stem"], c)] = r["bin"]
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
C1 = np.zeros((len(NEED), nA), dtype=np.uint8)
with open(R + "clusters_95_n88.tsv") as fh:
    for l in fh:
        r, m = l.rstrip("\n").split("\t"); i = IDX.get(r)
        if i is None: continue
        s, g = m.split("__", 1); a = SF.get(s)
        if a is None: continue
        b = CTA.get((s, g.rsplit("_", 1)[0])); c = 3 if b is None else 1 if SC[b] == SC[PL[r]] else 2
        if C1[i, a] == 0 or c < C1[i, a]: C1[i, a] = c
CL = ("EU", "GU", "KWP", "K"); BY = collections.defaultdict(lambda: {c: [] for c in CL})
for r, b in PL.items():
    if CLS[r] in BY[b]: BY[b][CLS[r]].append(IDX[r])
SRC = {r["bin"]: r["stem"] for r in REPS}; SA = {b: s.split(".", 1)[0] for b, s in SRC.items()}
OKB = [b for b in sorted(BY) if len(BY[b]["K"]) >= 100 and SRC[b] in sj]
rnd = random.Random(46); KA = {}; KB = {}
for b in OKB:
    k = sorted(BY[b]["K"]); rnd.shuffle(k); KA[b] = np.array(k[:len(k) // 2]); KB[b] = np.array(k[len(k) // 2:])
LOG = []; PAIRS = ["rep\tclass\tmag\tfroglet\tmarker_bin\texpected_bin\tdepth_consistent\tdetected\tcluster_assembled\n"]
def say(*a):
    t = "\t".join(str(v) for v in a); print(t, flush=True); LOG.append(t + "\n")
CNT = np.zeros((4, 96), dtype=np.int64); rs = np.random.RandomState(47); Q = collections.defaultdict(set); cells = 0
COUNTS = ["mag\tclass\tmarker_bin\texpected_bin\tdetected\tcluster_assembled\tpairs\n"]
for b in OKB:
    js = sj[SRC[b]]; ka = KA[b]; d = np.median(MA[ka] / LV[ka, None], axis=0); ds = float(np.median(M[ka, js] / LV[ka]))
    d[ai[SA[b]]] = 0.0
    ra = M[ka, js] / LV[ka]; km = ka[(ds * LV[ka] >= LAM) & (ra >= ds / 3) & (ra <= 3 * ds)]
    ta = LV[km, None] * d[None, :] >= LAM; nt = ta.sum(0); za = (ta & (MA[km] == 0)).sum(0)
    kb = np.where(nt >= 30, np.digitize(za / np.maximum(nt, 1), [0.01, 0.05, 0.20]), -1)
    cells += int((kb >= 0).sum())
    for ci, c in enumerate(CL):
        ix = KB[b] if c == "K" else np.array(BY[b][c], dtype=int)
        if not len(ix): continue
        ix = ix[(ds * LV[ix] >= LAM) & (M[ix, js] >= 1)]
        if not len(ix): continue
        r = M[ix, js] / LV[ix]; dc = (r >= ds / 3) & (r <= 3 * ds)
        X = LV[ix, None] * d[None, :]; tt = (X >= LAM) & (kb >= 0)[None, :]; det = MA[ix] > 0; eb = np.digitize(X, [3 * LAM, 10 * LAM])
        code = ((np.maximum(kb, 0)[None, :] * 3 + eb) * 2 + det) * 4 + C1[ix]; cm = np.bincount(code[tt], minlength=96); CNT[ci] += cm
        COUNTS += ["%s\t%s\t%d\t%d\t%d\t%d\t%d\n" % (b, c, k // 24, k // 8 % 3, k // 4 % 2, k % 4, cm[k]) for k in np.nonzero(cm)[0]]
        sel = tt & (~det | (rs.random_sample(tt.shape) < PCT[c]))
        for x, y in zip(*np.nonzero(sel)):
            i = ix[x]; Q[ANI[y]].add(i)
            PAIRS.append("%s\t%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d\n" % (NEED[i], c, b, ANI[y], kb[y], eb[x, y], dc[x], det[x, y], C1[i, y]))
CNT = CNT.reshape(4, 4, 3, 2, 4); eu = CNT[0]; tot = (int(eu.sum()), int(eu[:, :, 0].sum()))
CNT = np.stack([CNT[:, 0], CNT[:, 1] + CNT[:, 2], CNT[:, 3]], axis=1)
say("samples", len(stems), "froglets", nA, "MAGs in the frame", len(OKB), "binned cells", cells, "| EU pairs %d, undetected %d (Step 46g: %d and %d)" % (tot + EXP))
say("MAGs of these samples in step38a_clusters.tsv", NM, "contigs on them", len(CTA), "| protein files in catalog/by_assembly_new %d, in the shared by_assembly %d, of %d samples" % (NP[0], NP[1], len(stems)))
if tot != EXP: raise SystemExit("ABORT: the frame does not reproduce Step 46g; nothing written")
GN = ("all binned cells", "markers missed < 1%", "markers missed 1 to 20%", "markers missed >= 20%"); EN = ("10 to 30", "30 to 100", ">= 100")
HD = ("class", "reads", "pairs", "same 95% cluster assembled in the froglet", "on a MAG of the same species cluster", "on another MAG", "on an unbinned contig",
      "not assembled", "% assembled", "% on a MAG of the same species cluster")
def row(lab, c, v):
    for dt, nm in ((1, "detected"), (0, "undetected")):
        x = v[dt]; n = int(x.sum()); asm = int(x[1:].sum())
        say(lab, "K (half B)" if c == "K" else c, nm, n, asm, int(x[1]), int(x[2]), int(x[3]), int(x[0]), "%.2f" % (100 * asm / n) if n else "NA", "%.2f" % (100 * x[1] / n) if n else "NA")
say("(1) cells", *HD)
for g in range(4):
    for ci, c in enumerate(CL): row(GN[g], c, CNT[ci].sum((0, 1)) if g == 0 else CNT[ci][g - 1].sum(0))
say("(2) expected reads, all binned cells", *HD)
for e in range(3):
    for ci, c in enumerate(CL): row(EN[e], c, CNT[ci][:, e].sum(0))
need = collections.defaultdict(set)
for a in Q:
    for i in Q[a]: s, g = NEED[i].split("__", 1); need[s].add(g)
SEQ = {}
for s in sorted(need):
    k = None
    if not os.path.exists(prot(s)): raise SystemExit("ABORT: no protein file for " + s + "; nothing written")
    with gzip.open(prot(s), "rt") as fh:
        for l in fh:
            if l[0] == ">":
                g = l[1:].split()[0]; g = g[len(s) + 2:] if g.startswith(s + "__") else g; k = s + "__" + g if g in need[s] else None
                if k: SEQ[k] = []
            elif k: SEQ[k].append(l.strip())
miss = sum(1 for a in Q for i in Q[a] if not SEQ.get(NEED[i]))
if miss: raise SystemExit("ABORT: %d query proteins not found in the protein files; nothing written" % miss)
SEQ = {k: "".join(v).replace("*", "") for k, v in SEQ.items()}; odd = sum(1 for k, v in SEQ.items() if 3 * len(v) not in (LEN[k], LEN[k] - 3))
os.makedirs(O + "q"); tg = open(O + "targets.tsv", "w"); nq = 0
with gzip.open(O + "pairs_searched.tsv.gz", "wt") as fh: fh.writelines(PAIRS)
with gzip.open(O + "step47a_counts.tsv.gz", "wt") as fh: fh.writelines(COUNTS)
for a in ANI:
    if a not in Q: continue
    with open(O + "q/" + a + ".faa", "w") as fh:
        for i in sorted(Q[a]): fh.write(">" + NEED[i] + "\n" + SEQ[NEED[i]] + "\n"); nq += 1
    tg.write(a + "\t" + " ".join(prot(s) for s in stems if SF[s] == ai[a]) + "\n")
tg.close()
say("(3) queries written", "froglets %d" % len(Q), "query proteins %d" % nq, "distinct reps %d" % len(SEQ), "pairs in pairs_searched.tsv.gz %d" % (len(PAIRS) - 1),
    "rows in step47a_counts.tsv.gz %d" % (len(COUNTS) - 1), "reps whose protein length disagrees with the catalog CDS length %d" % odd)
with open(O + "step47a_frame.txt", "w") as fh: fh.writelines(LOG)
