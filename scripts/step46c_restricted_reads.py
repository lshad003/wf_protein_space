# Step 46c: read-level test of the Step 46b result (WF22 egg-mass-restricted reps, Step 34c3 assembly presence, EU and the
# K baseline, placed in representative MAGs). (a) Detection resolution: breadth (fraction of a MAG's marker reps with >= 1
# read) for the 416 MAGs in the 15 WF22 animals, histogram and by the cohort the MAG came from. Markers = MAG-specific
# strict_final reps (members in that MAG only, among the 416), restricted reps excluded; MAGs with < 50 markers excluded.
# (b) Length-normalised test per restricted rep placed in exactly one MAG. Species depth in an animal = median over markers
# of reads / CDS length (catalog/db/LsPS_CDS_95_supported.fasta, the mapping reference); expected reads for the restricted
# gene = depth x its CDS length. Present = >= 1 read in any animal of the other WF22 egg masses (reads may include
# cross-mapping); absent = 0 reads there although expected >= lambda in at least one such animal (lambda 10 or 30);
# undetermined = 0 reads and no such animal. Own egg mass as positive control. Primary and MAPQ >= 10 count matrices.
# Restricted sets recomputed with the Step 34c3 rules and checked against results/step34c3_eggmass_recurrence.tsv (aborts
# on mismatch). Confound: STP1710.7 occurs only in WF22 EM3. Descriptive. Output written to a .part file and renamed on
# success: results/step46/step46c_restricted_reads.txt.
import os, gzip, csv, random, collections
import numpy as np
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step45/"; O = R + "step46/"
OUT = O + "step46c_restricted_reads.txt"; os.makedirs(O, exist_ok=True)
if os.path.exists(OUT): raise SystemExit("REFUSING: " + OUT + " exists")
FA = W + "/catalog/db/LsPS_CDS_95_supported.fasta"
if not os.path.exists(FA): raise SystemExit("ABORT: missing " + FA)
TMP = OUT + ".part"; out = open(TMP, "w")
def say(*a):
    t = "\t".join(str(v) for v in a); print(t, flush=True); out.write(t + "\n")
meta = {}
with open(W + "/metadata/samples_88_treatment.tsv") as fh:
    h = next(fh).rstrip("\n").split("\t")
    for l in fh:
        f = dict(zip(h, l.rstrip("\n").split("\t"))); meta[f["stem"]] = f
d22 = {}
with open(W + "/metadata/wf22_design.tsv") as fh:
    next(fh)
    for l in fh:
        s, a, t, e, m = l.rstrip("\n").split("\t"); d22[s] = (a, int(m))
w22 = [s for s in meta if meta[s]["cohort"] == "WF22"]
mon = collections.defaultdict(set)
for s in w22: mon[d22[s][0]].add(d22[s][1])
shared = set.intersection(*mon.values())
keep = [s for s in w22 if d22[s][1] in shared]
animal = {s: s.split(".", 1)[0] for s in keep}
em = {animal[s]: meta[s]["egg_mass_cohort"] for s in keep}
animals = sorted(em); ai = {a: i for i, a in enumerate(animals)}; EMS = sorted(set(em.values()))
say("WF22 months shared by all animals", sorted(shared), "animals", len(animals), "retained samples", len(keep))
for e in EMS: say("  " + e, "animals", sum(1 for a in animals if em[a] == e))
EU, K, STRICT = [], [], set()
with open(R + "step34a_rep_origin_v2_final.tsv") as fh:
    h = next(fh).rstrip("\n").split("\t"); ic, ifn = h.index("class4"), h.index("strict_final")
    for l in fh:
        f = l.rstrip("\n").split("\t")
        if f[ifn] == "1":
            STRICT.add(f[0])
            if f[ic] == "EU": EU.append(f[0])
            elif f[ic] == "K": K.append(f[0])
if len(EU) != 41114: raise SystemExit("ABORT: expected 41,114 EU")
random.seed(343); Kb = sorted(random.sample(sorted(K), len(EU)))
SETS = {"EU": sorted(EU), "K": Kb}; idx = {}
for nm, L in SETS.items():
    for i, r in enumerate(L): idx[r] = (nm, i)
REPS = list(csv.DictReader(open(D + "reps.tsv"), delimiter="\t")); CT = {}
for r in REPS:
    for l in open(R + "step38/genomes/" + r["bin"] + ".fa"):
        if l[0] == ">": CT[(r["stem"], l[1:].split()[0])] = r["bin"]
P = {nm: np.zeros((len(L), len(animals)), dtype=bool) for nm, L in SETS.items()}
INB = collections.defaultdict(set)
with open(R + "clusters_95_n88.tsv") as fh:
    for l in fh:
        r, m = l.rstrip("\n").split("\t"); s, g = m.split("__", 1)
        b = CT.get((s, g.rsplit("_", 1)[0]))
        if b is not None: INB[r].add(b)
        x = idx.get(r)
        if x is not None and s in animal: P[x[0]][x[1], ai[animal[s]]] = True
say("reps with a member in >= 1 representative MAG", len(INB), "MAGs reached", len({b for v in INB.values() for b in v}), "of", len(REPS))
def restricted(M):
    n = {e: M[:, [ai[a] for a in animals if em[a] == e]].sum(1) for e in EMS}; tot = sum(n.values()); res = {}
    for e in EMS:
        na = sum(1 for a in animals if em[a] == e)
        res[e] = np.where((n[e] >= 3) & (n[e] >= 0.5 * na) & (tot - n[e] == 0))[0]
    return res
RS = {nm: restricted(P[nm]) for nm in SETS}; ref = {}
with open(R + "step34c3_eggmass_recurrence.tsv") as fh:
    h = next(fh).rstrip("\n").split("\t")
    for l in fh:
        f = dict(zip(h, l.rstrip("\n").split("\t")))
        if f["year"] == "WF22" and f["presence"] == "assembly": ref[(f["set"], f["egg_mass"])] = int(f["restricted"])
for nm in SETS:
    for e in EMS:
        say("restricted reps", nm, e, len(RS[nm][e]), "Step 34c3", ref.get((nm, e)))
        if ref.get((nm, e)) != len(RS[nm][e]): raise SystemExit("ABORT: does not reproduce Step 34c3")
SPEC = collections.defaultdict(list)
for r, bs in INB.items():
    if len(bs) == 1 and r in STRICT: SPEC[next(iter(bs))].append(r)
PL = {(nm, e): [(SETS[nm][i], next(iter(INB[SETS[nm][i]]))) for i in RS[nm][e] if len(INB.get(SETS[nm][i], ())) == 1]
      for nm in SETS for e in EMS}
RR = {r for v in PL.values() for r, b in v}
SPI = {r: (b, i) for b, L in SPEC.items() for i, r in enumerate(L)}
KI = {b: [i for i, r in enumerate(L) if r not in RR] for b, L in SPEC.items()}
OKB = {b for b in SPEC if len(KI[b]) >= 50}
say("MAGs with >= 50 markers", len(OKB), "of", len(SPEC), "median markers", int(np.median([len(KI[b]) for b in SPEC])))
NEEDL = set(SPI) | RR; LEN = {}; cur = None
with open(FA) as fh:
    for l in fh:
        if l[0] == ">":
            cur = l[1:].split()[0]; cur = cur if cur in NEEDL else None
            if cur: LEN[cur] = 0
        elif cur: LEN[cur] += len(l.strip())
if len(LEN) != len(NEEDL) or min(LEN.values()) == 0: raise SystemExit("ABORT: CDS lengths missing or zero for some reps")
ML = {b: np.array([LEN[SPEC[b][i]] for i in KI[b]], float) for b in OKB}
COH = {r["bin"]: r["cohort"] for r in REPS}
for mat in ("primary", "mapq10"):
    DEP = {b: np.zeros((len(L), len(animals))) for b, L in SPEC.items()}; GR = {}; seen = 0
    with gzip.open(R + "count_matrix_%s_n88.tsv.gz" % mat, "rt") as fh:
        cols = next(fh).rstrip("\n").split("\t")[1:]
        cj = [(j, ai[animal[s]]) for j, s in enumerate(cols) if s in animal]
        for l in fh:
            r, rest = l.split("\t", 1); x = SPI.get(r)
            if x is None and r not in RR: continue
            v = rest.rstrip("\n").split("\t"); sm = np.zeros(len(animals))
            for j, a in cj: sm[a] += float(v[j])
            if x is not None: DEP[x[0]][x[1]] = sm; seen += 1
            if r in RR: GR[r] = sm
    if seen != len(SPI) or len(GR) != len(RR): raise SystemExit("ABORT: rows missing from the %s matrix" % mat)
    BRD = {b: (DEP[b][KI[b]] >= 1).mean(0) for b in OKB}
    DPB = {b: np.median(DEP[b][KI[b]] / ML[b][:, None], 0) for b in OKB}
    E = [0, 0.01, 0.1, 0.25, 0.5, 0.9, 1.01]; H = np.histogram(np.concatenate([BRD[b] for b in OKB]), E)[0]
    LB = ("[0, 0.01)", "[0.01, 0.1)", "[0.1, 0.25)", "[0.25, 0.5)", "[0.5, 0.9)", "[0.9, 1]")
    say("(a) " + mat, "MAG x WF22-animal cells by breadth", *["%s: %d" % (LB[k], H[k]) for k in range(6)])
    for c in sorted(set(COH.values())):
        B = [b for b in OKB if COH.get(b) == c]
        if B: say("  MAGs from " + c, len(B), "median mean breadth %.2f" % np.median([BRD[b].mean() for b in B]),
                  "breadth >= 0.5 in all %d WF22 animals: %d" % (len(animals), sum(bool((BRD[b] >= 0.5).all()) for b in B)),
                  "in none: %d" % sum(bool((BRD[b] < 0.5).all()) for b in B))
    say("(b) " + mat, "egg mass", "set", "lambda (expected reads)", "restricted reps placed in one MAG", "MAG with < 50 markers",
        "own egg mass: expected >= lambda", "own egg mass: of those, gene has reads", "other egg masses: present (>= 1 read)",
        "median max observed/expected among present", "other egg masses: absent (0 reads, expected >= lambda)", "distinct species absent",
        "undetermined (0 reads, expected < lambda)")
    def call(r, b, own, lam):
        g = GR[r]; x = DPB[b] * LEN[r]
        if (g[~own] >= 1).any():
            k = ~own & (x > 0); return "present", (float((g[k] / x[k]).max()) if k.any() else float("nan"))
        return ("absent" if (~own & (x >= lam)).any() else "undetermined"), None
    for e in EMS:
        own = np.array([em[a] == e for a in animals])
        for nm in SETS:
            for lam in (10, 30):
                C = collections.Counter(); SA = set(); RT = []; io = iok = 0
                for r, b in PL[(nm, e)]:
                    if b not in OKB: C["few"] += 1; continue
                    x = DPB[b] * LEN[r]; ho = own & (x >= lam)
                    if ho.any(): io += 1; iok += bool((GR[r][ho] >= 1).any())
                    k, rt = call(r, b, own, lam); C[k] += 1
                    if k == "absent": SA.add(b)
                    if rt is not None: RT.append(rt)
                say("", e, nm, lam, len(PL[(nm, e)]), C["few"], io, iok, C["present"], "%.3f" % np.nanmedian(RT) if RT else "NA",
                    C["absent"], len(SA), C["undetermined"])
    if mat == "primary":
        TAX = {x["bin"]: x["tax"].split(";") for x in csv.DictReader(open(D + "step45e_joined.tsv"), delimiter="\t")}
        say("(b) per species, primary, EU, lambda 10", "egg mass", "bin", "placed in one MAG", "absent", "present", "undetermined", "family;genus")
        for e in EMS:
            own = np.array([em[a] == e for a in animals]); C = collections.defaultdict(collections.Counter)
            for r, b in PL[("EU", e)]:
                C[b][call(r, b, own, 10)[0] if b in OKB else "few"] += 1
            for b, v in sorted(C.items(), key=lambda kv: -sum(kv[1].values())):
                say("", e, b, sum(v.values()), v["absent"], v["present"], v["undetermined"], ";".join(TAX.get(b, ["NA"] * 6)[4:6]))
out.close(); os.replace(TMP, OUT)
