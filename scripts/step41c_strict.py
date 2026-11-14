# STRICT VARIANT (2026-11-12): K, KWP, GU limited to strict_final 1 reps (the 1,359,273-rep catalog); outputs in *s/ folders.
# Step 41c: opportunity-matched lineage spread of conserved neighbour pairs (Step 41b output). Pairs seen in >= 2
# froglets with >= 2 binned occurrences. Strata = froglets (2, 3-4, 5-9, 10+) x binned occurrences (2-3, 4-9, 10-29,
# 30+). Per category: raw and standardized percent multi_species (>= 2 species clusters, not multi_genus) and
# multi_genus (>= 2 genera each with >= 2 froglets). Standard = stratum mix of all pairs containing an EU family.
# Coverage = share of that mix in strata where the category has pairs. 41a EU label checked: strict_final, 41,114 reps.
import gzip, collections
O = "/bigdata/stajichlab/lshad003/wf_protein_space/results/step41s/"
def fb(f): return 0 if f == 2 else 1 if f <= 4 else 2 if f <= 9 else 3
def bb(b): return 0 if b <= 3 else 1 if b <= 9 else 2 if b <= 29 else 3
N = collections.defaultdict(collections.Counter); MS = collections.defaultdict(collections.Counter)
MG = collections.defaultdict(collections.Counter); REF = collections.Counter(); BV = collections.defaultdict(list)
with gzip.open(O + "step41b_pairs_ge2.tsv.gz", "rt") as fh:
    ix = {k: i for i, k in enumerate(next(fh).rstrip("\n").split("\t"))}
    for l in fh:
        f = l.rstrip("\n").split("\t"); fr = int(f[ix["froglets"]]); b = int(f[ix["binned"]])
        if fr < 2 or b < 2: continue
        x = f[ix["category"]]; t = f[ix["tier"]]; s = (fb(fr), bb(b))
        N[x][s] += 1; MS[x][s] += t == "multi_species"; MG[x][s] += t == "multi_genus"; BV[x].append(b)
        if "EU" in x.split("-"): REF[s] += 1
R = sum(REF.values()); out = open(O + "step41c_matched_pairs.txt", "w")
def say(*a):
    t = "\t".join(str(v) for v in a); print(t, flush=True); out.write(t + "\n")
say("reference mix: pairs containing an EU family, froglets >= 2, binned >= 2:", R)
say("category", "pairs", "median binned", "raw multi_species_only %", "raw multi_genus %", "std multi_species_only %", "std multi_genus %", "std >= 2 species %", "coverage %")
for x in sorted(N, key=lambda x: -sum(N[x].values())):
    n = sum(N[x].values()); c = [s for s in REF if N[x][s]]; w = sum(REF[s] for s in c); v = sorted(BV[x])
    sms = sum(REF[s] * MS[x][s] / N[x][s] for s in c) / w if w else 0; smg = sum(REF[s] * MG[x][s] / N[x][s] for s in c) / w if w else 0
    say(x, n, v[len(v) // 2], "%.2f" % (100.0 * sum(MS[x].values()) / n), "%.2f" % (100.0 * sum(MG[x].values()) / n),
        "%.2f" % (100 * sms), "%.2f" % (100 * smg), "%.2f" % (100 * (sms + smg)), "%.1f" % (100.0 * w / R if R else 0))
say("== multi_genus % (pairs) per stratum, froglet bin x binned bin; bins: froglets 2|3-4|5-9|10+, binned 2-3|4-9|10-29|30+")
K = [x for x in ("K-K", "EU-K", "GU-K", "EU-EU", "GU-GU") if x in N]
say("stratum", "EU reference pairs", *K)
for s in sorted(REF):
    say("%d,%d" % s, REF[s], *["%.2f (%d)" % (100.0 * MG[x][s] / N[x][s], N[x][s]) if N[x][s] else "NA" for x in K])
out.close()
