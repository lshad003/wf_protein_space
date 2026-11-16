# Step 46b: are the WF22 egg-mass-restricted reps (Step 34c3, assembly presence) restricted because whole species occur in
# one egg mass, or because species shared across egg masses carry egg-mass-specific genes? EU reps and the Step 34c3 K
# baseline (random 41,114 strict_final K reps, seed 343). Restricted sets are recomputed with the Step 34c3 rules (WF22
# months shared by all animals; presence = any member assembled from the animal; within-recurrent = present in >= 3 and
# >= 50% of the egg mass's animals; restricted = within-recurrent and absent from the other WF22 egg masses) and checked
# against results/step34c3_eggmass_recurrence.tsv (aborts on any mismatch).
# A rep is placed in a representative MAG (results/step45/reps.tsv, 416) if any member lies on a contig of that bin.
# Species detection by reads (results/count_matrix_primary_n88.tsv.gz, primary): per MAG, its MAG-specific strict_final
# reps (members in that MAG only, among the 416); per WF22 animal, the fraction of those reps with >= 1 read summed over
# the animal's retained samples (breadth); detected at breadth >= 0.10, 0.25, 0.50.
# For placed restricted reps: species shared = the MAG's species is detected in an animal of another WF22 egg mass;
# species restricted = detected in none. Distinct species are counted. Confound: STP1710.7 occurs only in WF22 EM3.
# Descriptive. Output results/step46/step46b_restricted_decomposition.txt.
import os, gzip, csv, random, collections
import numpy as np
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step45/"; O = R + "step46/"
OUT = O + "step46b_restricted_decomposition.txt"; os.makedirs(O, exist_ok=True)
if os.path.exists(OUT): raise SystemExit("REFUSING: " + OUT + " exists")
out = open(OUT, "w")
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
need = {r: b for b, L in SPEC.items() for r in L}
say("MAGs with MAG-specific strict reps", len(SPEC), "median reps per MAG", int(np.median([len(v) for v in SPEC.values()])))
HIT = {b: np.zeros(len(animals)) for b in SPEC}
with gzip.open(R + "count_matrix_primary_n88.tsv.gz", "rt") as fh:
    cols = next(fh).rstrip("\n").split("\t")[1:]
    cj = [(j, ai[animal[s]]) for j, s in enumerate(cols) if s in animal]; seen = 0
    for l in fh:
        r, rest = l.split("\t", 1); b = need.get(r)
        if b is None: continue
        seen += 1; v = rest.rstrip("\n").split("\t"); sm = np.zeros(len(animals))
        for j, a in cj: sm[a] += float(v[j])
        HIT[b] += sm >= 1
if seen != len(need): raise SystemExit("ABORT: MAG-specific reps missing from count matrix: %d of %d" % (seen, len(need)))
BR = {b: HIT[b] / len(SPEC[b]) for b in SPEC}
say("egg mass", "set", "breadth threshold", "restricted reps", "placed in >= 1 MAG", "placed in > 1 MAG", "species detected in own egg mass",
    "species shared (detected in another WF22 egg mass)", "species restricted", "MAG without specific reps", "distinct species shared", "distinct species restricted")
for e in EMS:
    own = np.array([em[a] == e for a in animals])
    for nm in SETS:
        L = SETS[nm]
        for t in (0.10, 0.25, 0.50):
            plc = multi = dself = sh = rr = nos = 0; SS = set(); SR = set()
            for i in RS[nm][e]:
                bs = INB.get(L[i], set())
                if not bs: continue
                plc += 1; multi += len(bs) > 1; bs2 = [b for b in bs if b in BR]
                if not bs2: nos += 1; continue
                dself += any((BR[b][own] >= t).any() for b in bs2); oth = [b for b in bs2 if (BR[b][~own] >= t).any()]
                if oth: sh += 1; SS.update(oth)
                else: rr += 1; SR.update(bs2)
            say(e, nm, "%.2f" % t, len(RS[nm][e]), plc, multi, dself, sh, rr, nos, len(SS), len(SR))
TAX = {x["bin"]: x["tax"] for x in csv.DictReader(open(D + "step45e_joined.tsv"), delimiter="\t")}
say("(per species, EU, breadth >= 0.25)", "egg mass", "bin", "restricted EU reps placed", "animals detected, own egg mass",
    "animals detected, other WF22 egg masses", "family;genus")
for e in EMS:
    own = np.array([em[a] == e for a in animals])
    for b, n in collections.Counter(b for i in RS["EU"][e] for b in INB.get(SETS["EU"][i], ())).most_common():
        d1, d2 = (int((BR[b][own] >= 0.25).sum()), int((BR[b][~own] >= 0.25).sum())) if b in BR else ("NA", "NA")
        tx = TAX.get(b, "").split(";")
        say("", e, b, n, d1, d2, ";".join(tx[4:6]) if len(tx) > 5 else "NA")
out.close()
