# Step 37b: gene table for contigs that carry a strict EU member, then EU counts per contig,
# EU-EU adjacency against the within-contig expectation, EU runs, unit proxy and RBS by class.
import os, sys, gzip, collections, statistics
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step37/"
OLD = "/bigdata/stajichlab/shared/projects/Herptile/Metagenome/Fecal/Proteins/by_assembly"
NEW = W + "/catalog/by_assembly_new"
os.makedirs(D, exist_ok=True)
LOG = open(D + "step37b_summary.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); LOG.write(t + "\n"); LOG.flush()
def tsv(p):
    with open(p) as fh:
        h = next(fh).rstrip("\n").split("\t")
        for l in fh: yield dict(zip(h, l.rstrip("\n").split("\t")))
def contig(g):
    s, rest = g.split("__", 1); c, n = rest.rsplit("_", 1); return s, c, int(n)
animal = lambda s: s.split(".", 1)[0]
meta = list(tsv(W + "/metadata/samples_88_treatment.tsv"))
S88 = {r["stem"] for r in meta}
if len(S88) != 88 or any(s.startswith("UHM586") for s in S88): raise SystemExit("ABORT: sample set")
ck = next((k for k in ("cohort", "wf_year", "year") if k in meta[0]), None)
COH = {r["stem"]: (r[ck] if ck else "NA") for r in meta}
say("metadata columns", ",".join(meta[0].keys()), "cohort column", ck)
EU = {r["rep"] for r in tsv(R + "step34a_rep_origin_v2_final.tsv") if r["class4"] == "EU" and r["strict_final"] == "1"}
if len(EU) != 41114: raise SystemExit("ABORT: strict_final EU reps %d" % len(EU))
FAM = {r["rep"]: r["family_rep"] for r in tsv(R + "step34c_strict_eu_nmpfams2.tsv") if r["rep"] in EU}
say("strict_final EU reps", len(EU), "with a 30% family", len(FAM))
tc = set(); nm = 0
for r in tsv(R + "step34h/strict_members.tsv"):
    if r["rep"] in EU and r["strict"] == "1":
        s, c, n = contig(r["member"])
        if s in S88: tc.add((s, c)); nm += 1
say("strict EU members in the 88", nm, "contigs", len(tc))
G = collections.defaultdict(dict)
for s in sorted({s for s, _ in tc}):
    p = NEW + "/" + s + ".aa.fa.gz"
    if not os.path.exists(p): p = OLD + "/" + s + ".aa.fa.gz"
    with gzip.open(p, "rt") as fh:
        for l in fh:
            if l[0] != ">": continue
            f = l[1:].rstrip("\n").split(" # "); c, n = f[0].strip().rsplit("_", 1)
            if (s, c) not in tc: continue
            a = dict(x.split("=", 1) for x in f[4].split(";") if "=" in x) if len(f) > 4 else {}
            G[(s, c)][int(n)] = (int(f[1]), int(f[2]), "+" if f[3] == "1" else "-", a.get("partial", "NA"),
                                 a.get("start_type", "NA"), a.get("rbs_motif", "NA"), a.get("gc_cont", "NA"))
if len(G) != len(tc): raise SystemExit("ABORT: contigs without Prodigal headers")
need = {"%s__%s_%d" % (s, c, n) for (s, c), g in G.items() for n in g}
say("genes on those contigs", len(need))
rep95 = {}
with open(R + "clusters_95_n88.tsv") as fh:
    for l in fh:
        r, m = l.rstrip("\n").split("\t")
        if m in need: rep95[m] = sys.intern(r)
reps = set(rep95.values()); cls = {}
for r in tsv(R + "fourway_classes_n88.tsv"):
    if r["rep"] in reps: cls[r["rep"]] = r["class4"]
n4 = len(cls)
for r in tsv(R + "rep_classes_n88.tsv"):
    if r["rep"] in reps and r["rep"] not in cls: cls[r["rep"]] = r["class"]
say("genes with a 95% rep", len(rep95), "reps", len(reps), "class from fourway", n4,
    "from rep_classes", len(cls) - n4, "none", len(reps - set(cls)))
del need
tab = {}
with gzip.open(D + "gene_table.tsv.gz", "wt") as o:
    o.write("stem\tcontig\tgene\tstart\tend\tstrand\tpartial\tstart_type\trbs_motif\tgc_cont\trep95\tclass\t"
            "rep_strict_final_EU\tfamily30\n")
    for (s, c) in sorted(G):
        g = []
        for n in sorted(G[(s, c)]):
            v = G[(s, c)][n]; r = rep95.get("%s__%s_%d" % (s, c, n), "none"); k = cls.get(r, "none")
            g.append((n,) + v + (r, k))
            o.write("\t".join(map(str, (s, c, n) + v + (r, k, int(r in EU), FAM.get(r, "-")))) + "\n")
        tab[(s, c)] = g
del G, rep95
# columns of a gene tuple: 0 idx, 1 start, 2 end, 3 strand, 4 partial, 5 start_type, 6 rbs, 7 gc, 8 rep95, 9 class
C = collections.Counter
cc, nEU, runlen, nb, rbs = C(), C(), C(), C(), C()
obs, exp = C(), C(); obs_ss = exp_ss = 0.0; tandem = 0; eu_strict = 0
unit = {50: C(), 100: C()}
pA, pC, pH = (collections.defaultdict(set) for _ in range(3))
rA, rC, rH = (collections.defaultdict(set) for _ in range(3))
rows = []
for (s, c), g in tab.items():
    a = animal(s); h = COH[s]; n = len(g); e = [x[9] == "EU" for x in g]; k = sum(e)
    for x in g: cc[x[9]] += 1; eu_strict += x[8] in EU
    nEU[min(k, 10)] += 1
    if n > 1:
        exp[a] += k * (k - 1) / n; ss = 0
        for i in range(n - 1):
            same = g[i][3] == g[i + 1][3]; ss += same
            if e[i]: nb[g[i + 1][9]] += 1
            if e[i + 1]: nb[g[i][9]] += 1
            if not (e[i] and e[i + 1]): continue
            obs[a] += 1; obs_ss += same
            if g[i][8] == g[i + 1][8]: tandem += 1; continue
            key = tuple(sorted((g[i][8], g[i + 1][8])))
            pA[key].add(a); pC[key].add((s, c)); pH[key].add(h)
        exp_ss += ss * k * (k - 1) / (n * (n - 1))
    best = 0; i = 0
    while i < n:
        if not e[i]: i += 1; continue
        j = i
        while j < n and e[j]: j += 1
        L = j - i; runlen[min(L, 5)] += 1; best = max(best, L)
        if L >= 3:
            sig = tuple(x[8] for x in g[i:j]); sig = min(sig, sig[::-1])
            rA[sig].add(a); rC[sig].add((s, c)); rH[sig].add(h)
        i = j
    rows.append((k, best, n, s, c, g[-1][2]))
    for i, x in enumerate(g):
        if x[5] not in ("Edge", "NA"):
            L = x[2] - x[1] + 1; lb = "<300nt" if L < 300 else ("300-599nt" if L < 600 else ">=600nt")
            rbs[(x[9], lb, x[6] != "None")] += 1
        if 0 < i < n - 1:
            for T in (50, 100):
                left = g[i - 1][3] == x[3] and x[1] - g[i - 1][2] - 1 <= T
                right = g[i + 1][3] == x[3] and g[i + 1][1] - x[2] - 1 <= T
                unit[T][(x[9], not (left or right))] += 1
rows.sort(key=lambda r: (-r[0], -r[1], r[3], r[4]))
with open(D + "contig_eu_summary.tsv", "w") as o:
    o.write("stem\tanimal\tcohort\tcontig\tn_genes\tn_EU\tlongest_EU_run\tlast_gene_end\n")
    for k, b, n, s, c, end in rows: o.write("\t".join(map(str, (s, animal(s), COH[s], c, n, k, b, end))) + "\n")
with open(D + "eu_adjacent_pairs.tsv", "w") as o:
    o.write("rep_a\trep_b\tfamily_a\tfamily_b\tn_animals\tn_cohorts\tn_contigs\n")
    for k in sorted(pA, key=lambda k: (-len(pA[k]), k)):
        o.write("\t".join(map(str, k + (FAM.get(k[0], "-"), FAM.get(k[1], "-"), len(pA[k]), len(pH[k]), len(pC[k])))) + "\n")
with open(D + "eu_runs.tsv", "w") as o:
    o.write("run_length\tn_animals\tn_cohorts\tn_contigs\texample_contig\treps\n")
    for k in sorted(rA, key=lambda k: (-len(rA[k]), -len(k), k)):
        o.write("\t".join(map(str, (len(k), len(rA[k]), len(rH[k]), len(rC[k]), "%s__%s" % sorted(rC[k])[0], ",".join(k)))) + "\n")
tot = sum(cc.values())
say("== genes by class on these contigs", tot, "EU genes with a strict_final rep", eu_strict)
for k, v in sorted(cc.items()): say(k, v, "%.2f" % (100.0 * v / tot))
say("== contigs by number of EU genes (10 = 10 or more)")
for k, v in sorted(nEU.items()): say(k, v)
say("== top 20 contigs: n_EU, longest_run, n_genes, stem, contig, last_gene_end")
for r in rows[:20]: say(*r)
O, E = sum(obs.values()), sum(exp.values())
say("== adjacent EU-EU pairs", "observed", O, "expected", "%.1f" % E, "ratio", "%.2f" % (O / E), "same 95% cluster", tandem)
say("same strand only", "observed", int(obs_ss), "expected", "%.1f" % exp_ss, "ratio", "%.2f" % (obs_ss / exp_ss))
ra = sorted(obs[a] / exp[a] for a in exp if exp[a] > 0)
say("per animal ratio", "animals", len(ra), "min", "%.2f" % ra[0], "median", "%.2f" % statistics.median(ra), "max", "%.2f" % ra[-1])
for nm, d, hh in (("pairs of different clusters", pA, pH), ("runs of 3 or more", rA, rH)):
    v = [len(x) for x in d.values()]
    say("== " + nm, len(v), "in 2+ animals", sum(x >= 2 for x in v), "5+", sum(x >= 5 for x in v), "10+", sum(x >= 10 for x in v),
        "10+ animals and 2+ cohorts", sum(len(d[k]) >= 10 and len(hh[k]) >= 2 for k in d))
say("== EU runs by length (5 = 5 or more)")
for k, v in sorted(runlen.items()): say(k, v)
say("== class of genes next to an EU gene")
for k, v in sorted(nb.items()): say(k, v, "%.2f" % (100.0 * v / sum(nb.values())))
for T in (50, 100):
    say("== interior genes alone in their unit (same strand, gap <= %d bp): class, alone, all, pct" % T)
    for k in sorted({k for k, _ in unit[T]}):
        al, al0 = unit[T][(k, True)], unit[T][(k, False)]; say(k, al, al + al0, "%.2f" % (100.0 * al / (al + al0)))
say("== RBS motif present (genes with a real start): class, length, with motif, all, pct")
for k, lb in sorted({(k, lb) for k, lb, _ in rbs}):
    y, n0 = rbs[(k, lb, True)], rbs[(k, lb, False)]; say(k, lb, y, y + n0, "%.2f" % (100.0 * y / (y + n0)))
LOG.close()
