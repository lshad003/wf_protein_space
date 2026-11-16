# Step 45e: Patrick Q2. Does unknown load (EU, GU share of strict-class genes per MAG, Step 45d) rise with lineage
# novelty? One representative MAG per species cluster (Step 45a, 416). Novelty from GTDB-Tk 2.8.0 with GTDB r232
# (Step 45b): described species / novel species / novel genus / novel family or higher (first empty rank); also
# closest_genome_ani where a reference is close. Quasi-binomial GLM on gene counts with completeness, contamination,
# log10 genome size and viral bp fraction; standard errors clustered by GTDB family (order when the family is novel).
# A rise of EU with novelty is expected from reference bias alone (EU = no database hit); the GU contrast and the
# residual list are the informative parts. Descriptive; related lineages are not fully independent.
import csv, math, os, statistics
try:
    import numpy as np, statsmodels.api as sm
    from scipy.stats import spearmanr
except ImportError as e: raise SystemExit("REFUSING: needs numpy, scipy and statsmodels (%s)" % e)
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; D = W + "/results/step45/"
if os.path.exists(D + "step45e_novelty_load.txt"): raise SystemExit("REFUSING: output exists")
T = {r["bin"]: r for r in csv.DictReader(open(D + "step45d_mag_table.tsv"), delimiter="\t")}
G = {r["user_genome"]: r for r in csv.DictReader(open(D + "gtdbtk/gtdbtk.bac120.summary.tsv"), delimiter="\t")}
miss = [b for b in T if b not in G]
if miss: raise SystemExit("REFUSING: %d MAGs without a GTDB-Tk row, e.g. %s" % (len(miss), miss[0]))
NAMES = ("described species", "novel species", "novel genus", "novel family or higher")
def rank(cl):
    if not cl.startswith("d__"): return 3, "unclassified"
    x = dict(t.split("__", 1) for t in cl.split(";") if "__" in t)
    if x.get("s"): return 0, "f__" + x.get("f", "")
    if x.get("g"): return 1, "f__" + x.get("f", "")
    if x.get("f"): return 2, "f__" + x["f"]
    return 3, "o__" + x.get("o", "")
def num(v): return float(v) if v not in ("N/A", "NA", "") else None
ROWS = []; ZERO = 0
for b, r in T.items():
    g = G[b]; k, fam = rank(g["classification"]); st = sum(int(r["genes_" + c]) for c in ("K", "KWP", "GU", "EU"))
    if not st: ZERO += 1; continue
    vst = sum(int(r["viral_" + c]) for c in ("K", "KWP", "GU", "EU"))
    ROWS.append(dict(bin=b, rank=k, fam=fam, st=st, eu=int(r["genes_EU"]), gu=int(r["genes_GU"]), eunv=int(r["genes_EU"]) - int(r["viral_EU"]),
                     stnv=st - vst, comp=float(r["completeness"]), cont=float(r["contamination"]), lsize=math.log10(int(r["size_bp"])),
                     vir=float(r["viral_bp_frac"]), ani=num(g["closest_genome_ani"]), red=num(g["red_value"]), tax=g["classification"]))
out = open(D + "step45e_novelty_load.txt", "w")
def say(*a):
    t = "\t".join(str(v) for v in a); print(t, flush=True); out.write(t + "\n")
def md(v): return "%.2f" % statistics.median(v) if v else "NA"
say("MAGs", len(ROWS), "| without strict-class genes (left out)", ZERO, "| GTDB-Tk 2.8.0, GTDB r232")
say("rank", "MAGs", "median EU %", "median GU %", "median non-viral EU %", "median viral bp %", "median completeness")
for k in range(4):
    S = [x for x in ROWS if x["rank"] == k]
    if S: say(NAMES[k], len(S), md([100 * x["eu"] / x["st"] for x in S]), md([100 * x["gu"] / x["st"] for x in S]),
              md([100 * x["eunv"] / x["stnv"] for x in S if x["stnv"]]), md([100 * x["vir"] for x in S]), md([x["comp"] for x in S]))
LV = [j for j in (1, 2, 3) if any(x["rank"] == j for x in ROWS)]
FAM = np.unique([x["fam"] for x in ROWS], return_inverse=True)[1]
def glm(yk, nk, label):
    y = np.array([x[yk] for x in ROWS], float); n = np.array([x[nk] for x in ROWS], float)
    X = np.column_stack([[float(x["rank"] == j) for x in ROWS] for j in LV] + [[x[c] for x in ROWS] for c in ("comp", "cont", "lsize", "vir")])
    m = sm.GLM(np.column_stack([y, n - y]), sm.add_constant(X), family=sm.families.Binomial()).fit(scale="X2", cov_type="cluster", cov_kwds={"groups": FAM})
    say("== quasi-binomial GLM:", label, "| MAGs", len(ROWS), "| family clusters", FAM.max() + 1, "| Pearson dispersion %.2f" % (m.pearson_chi2 / m.df_resid))
    for nm, b, (lo, hi), p in zip(["intercept"] + [NAMES[j] + " vs described" for j in LV] + ["completeness", "contamination", "log10 size", "viral bp fraction"],
                                  m.params, m.conf_int(), m.pvalues):
        say(nm, "OR %.3f" % math.exp(b), "95%% CI %.3f-%.3f" % (math.exp(lo), math.exp(hi)), "p %.2g" % p)
    return m
m = glm("eu", "st", "EU genes / strict-class genes")
glm("eunv", "stnv", "non-viral EU genes / non-viral strict-class genes")
glm("gu", "st", "GU genes / strict-class genes")
A = [x for x in ROWS if x["ani"] is not None]
if len(A) > 5:
    r1 = spearmanr([x["ani"] for x in A], [x["eu"] / x["st"] for x in A]); r2 = spearmanr([x["ani"] for x in A], [x["gu"] / x["st"] for x in A])
    say("Spearman vs closest_genome_ani, MAGs with a value", len(A), "| EU rho %.3f p %.2g" % (r1[0], r1[1]), "| GU rho %.3f p %.2g" % (r2[0], r2[1]))
say("== 15 MAGs with the most EU above model expectation: Pearson residual, bin, EU %, rank, classification")
for z, x in sorted(zip(m.resid_pearson, ROWS), key=lambda t: -t[0])[:15]:
    say("%.2f" % z, x["bin"], "%.2f" % (100 * x["eu"] / x["st"]), NAMES[x["rank"]], x["tax"])
out.close()
with open(D + "step45e_joined.tsv", "w") as o:
    K = ["bin", "rank", "fam", "st", "eu", "gu", "eunv", "stnv", "comp", "cont", "lsize", "vir", "ani", "red", "tax"]
    o.write("\t".join(K) + "\n")
    for x in ROWS: o.write("\t".join(str(x[k]) for k in K) + "\n")
