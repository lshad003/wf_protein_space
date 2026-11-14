# STRICT VARIANT (2026-11-12): K, KWP, GU limited to strict_final 1 reps (the 1,359,273-rep catalog); outputs in *s/ folders.
# Step 42a: which annotated Pfam families sit next to unknown genes? Step 37b gene table (all genes on contigs carrying a
# strict EU member). Focal classes: EU = rep_strict_final_EU true; GU, KWP, K = class column. For every focal gene, Pfam
# families of its neighbours within +-2 genes (same contig, ordered by start; strand ignored) are added to its 95%
# cluster, so each focal cluster counts once per Pfam however often it occurs. Pfam per 95% representative from
# results/pfam_hs/*.tblout (hmmsearch; col 1 protein, col 3 Pfam, col 18 included domains > 0). Per Pfam: % of EU, GU,
# KWP and K focal clusters with it nearby, out of focal clusters with any Pfam neighbour (the profile of annotated
# neighbours is compared, not how often neighbours are annotated); EU/K and GU/K ratios. K focal genes share the same
# EU-carrying contigs. Clusters on one element are not independent: ratios are descriptive, not tested.
import gzip, glob, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; O = R + "step42s/"; WIN = 2
import os; os.makedirs(O, exist_ok=True)
TRUE = {"1", "true", "True", "TRUE", "yes", "Y"}
rows = collections.defaultdict(list); reps = set()
STRICT = set()
for _l in open(R + "step34a_rep_origin_v2_final.tsv"):
    _f = _l.rstrip("\n").split("\t")
    if _f[-1] == "1": STRICT.add(_f[0])
with gzip.open(R + "step37/gene_table.tsv.gz", "rt") as fh:
    ix = {k: i for i, k in enumerate(next(fh).rstrip("\n").split("\t"))}
    for l in fh:
        f = l.rstrip("\n").split("\t"); r = f[ix["rep95"]]
        c = "EU" if f[ix["rep_strict_final_EU"]] in TRUE else f[ix["class"]] if f[ix["class"]] in ("GU", "KWP", "K") and f[ix["rep95"]] in STRICT else "other"
        rows[(f[0], f[1])].append((int(f[ix["start"]]), r, c)); reps.add(r)
print("contigs", len(rows), "| distinct 95% reps", len(reps), flush=True)
PF = collections.defaultdict(set); nf = 0
for fn in glob.glob(R + "pfam_hs/*.tblout"):
    nf += 1
    for l in open(fn):
        if l[0] == "#": continue
        f = l.split()
        if len(f) > 17 and f[0] in reps and f[17] != "0": PF[f[0]].add(f[2])
print("tblout files", nf, "| reps in gene table with >= 1 Pfam", len(PF), flush=True)
CLS = ("EU", "GU", "KWP", "K"); near = {c: collections.defaultdict(set) for c in CLS}; seen = {c: set() for c in CLS}
for g in rows.values():
    g.sort()
    for i, (_, r, c) in enumerate(g):
        if c not in seen: continue
        seen[c].add(r)
        for j in range(max(0, i - WIN), min(len(g), i + WIN + 1)):
            if j != i: near[c][r] |= PF.get(g[j][1], set())
N = {c: len(seen[c]) for c in CLS}; NA = {c: sum(1 for s in near[c].values() if s) for c in CLS}
cnt = {c: collections.Counter(p for s in near[c].values() for p in s) for c in CLS}
out = open(O + "step42a_neighbor_pfam.txt", "w")
def say(*a, quiet=False):
    t = "\t".join(str(x) for x in a); out.write(t + "\n")
    if not quiet: print(t, flush=True)
say("window +-%d genes" % WIN, "| focal clusters", N, "| with >= 1 Pfam neighbour",
    {c: "%.2f%%" % (100.0 * NA[c] / N[c]) if N[c] else "NA" for c in CLS}, "| pct below are of these")
def pct(c, p): return 100.0 * cnt[c][p] / NA[c] if NA[c] else 0.0
allp = set().union(*[set(cnt[c]) for c in CLS])
tab = []
for p in allp:
    k = pct("K", p); tab.append((p, (pct("EU", p) + 0.01) / (k + 0.01), (pct("GU", p) + 0.01) / (k + 0.01)))
hdr = ("pfam", "EU_n", "EU_pct", "GU_n", "GU_pct", "KWP_pct", "K_n", "K_pct", "EU/K", "GU/K")
def line(p, e, g, quiet=False):
    say(p, cnt["EU"][p], "%.2f" % pct("EU", p), cnt["GU"][p], "%.2f" % pct("GU", p), "%.2f" % pct("KWP", p),
        cnt["K"][p], "%.2f" % pct("K", p), "%.2f" % e, "%.2f" % g, quiet=quiet)
say("== 40 Pfams most enriched next to EU vs K (EU_n >= 30)"); say(*hdr)
for p, e, g in sorted([t for t in tab if cnt["EU"][t[0]] >= 30], key=lambda t: -t[1])[:40]: line(p, e, g)
say("== 15 most depleted next to EU vs K (K_pct >= 1)"); say(*hdr)
for p, e, g in sorted([t for t in tab if pct("K", t[0]) >= 1], key=lambda t: t[1])[:15]: line(p, e, g)
say("== all Pfams (file only)", quiet=True); say(*hdr, quiet=True)
for p, e, g in sorted(tab, key=lambda t: -t[1]): line(p, e, g, quiet=True)
out.close()
