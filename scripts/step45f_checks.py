# Step 45f: checks on Step 45e (Patrick Q2). (1) genes per Mb per MAG (matching sanity); (2) share of each MAG's genes in
# the strict catalog, by GTDB assignment (denominator bias); (3) EU share with all genes as denominator; (4) the
# family-assigned, genus-unresolved MAGs with their families; (5) family fixed-effects quasi-binomial GLM (assignment
# effect within families; levels with no MAG in a mixed family are reported as not estimable); (6) viral bp fraction
# with overlapping intervals merged, compared with Step 45d. Output results/step45/step45f_checks.txt.
import csv, math, os, statistics, collections
import numpy as np, statsmodels.api as sm
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step45/"; OUT = D + "step45f_checks.txt"
if os.path.exists(OUT): raise SystemExit("REFUSING: " + OUT + " exists")
T = {r["bin"]: r for r in csv.DictReader(open(D + "step45d_mag_table.tsv"), delimiter="\t")}
J = list(csv.DictReader(open(D + "step45e_joined.tsv"), delimiter="\t"))
NAMES = ("species assigned", "genus assigned, species unresolved", "family assigned, genus unresolved", "family unresolved")
for x in J:
    t = T[x["bin"]]; x["rank"] = int(x["rank"]); x["other"] = int(t["genes_other"])
    for k in ("st", "eu", "gu"): x[k] = int(x[k])
    for k in ("comp", "cont", "lsize", "vir"): x[k] = float(x[k])
    x["all"] = x["st"] + x["other"]; x["size"] = int(t["size_bp"]); x["gpm"] = x["all"] / (x["size"] / 1e6); x["vir45d"] = float(t["viral_bp_frac"])
out = open(OUT, "w")
def say(*a):
    t = "\t".join(str(v) for v in a); print(t, flush=True); out.write(t + "\n")
def md(v): return "%.2f" % statistics.median(v) if v else "NA"
G = sorted(x["gpm"] for x in J)
say("(1) genes per Mb of MAG: min %.0f, median %.0f, max %.0f; MAGs below 500 per Mb: %d of %d" % (G[0], statistics.median(G), G[-1], sum(g < 500 for g in G), len(G)))
say("(2, 3) assignment", "MAGs", "median % of genes in the strict catalog", "median EU % of strict genes", "median EU % of all genes", "median GU % of all genes")
for k in range(4):
    S = [x for x in J if x["rank"] == k]
    if S: say(NAMES[k], len(S), md([100 * x["st"] / x["all"] for x in S]), md([100 * x["eu"] / x["st"] for x in S]),
              md([100 * x["eu"] / x["all"] for x in S]), md([100 * x["gu"] / x["all"] for x in S]))
say("(4) family assigned, genus unresolved: bin, group, EU % of strict genes, completeness, classification")
for x in sorted((x for x in J if x["rank"] == 2), key=lambda x: x["fam"]):
    say(x["bin"], x["fam"], "%.2f" % (100 * x["eu"] / x["st"]), x["comp"], x["tax"])
FAMS = sorted({x["fam"] for x in J}); FI = {f: i for i, f in enumerate(FAMS)}; GRP = np.array([FI[x["fam"]] for x in J])
LV = [j for j in (1, 2, 3) if any(x["rank"] == j for x in J)]
MIX = {f for f in FAMS if len({x["rank"] for x in J if x["fam"] == f}) > 1}
say("(5) families with MAGs of more than one assignment level: %d of %d; genus-unresolved MAGs in them: %d of %d" %
    (len(MIX), len(FAMS), sum(1 for x in J if x["rank"] == 2 and x["fam"] in MIX), sum(1 for x in J if x["rank"] == 2)))
LVFE = [j for j in LV if any(x["rank"] == j and x["fam"] in MIX for x in J)]
def fit(yk, nk, label, fe):
    L = LVFE if fe else LV
    y = np.array([x[yk] for x in J], float); n = np.array([x[nk] for x in J], float)
    cols = [[float(x["rank"] == j) for x in J] for j in L] + [[x[c] for x in J] for c in ("comp", "cont", "lsize", "vir")]
    if fe: cols += [[float(x["fam"] == f) for x in J] for f in FAMS[1:]]
    m = sm.GLM(np.column_stack([y, n - y]), sm.add_constant(np.column_stack(cols)), family=sm.families.Binomial()).fit(
        scale="X2", cov_type="cluster", cov_kwds={"groups": GRP})
    say("==", label, "| family fixed effects" if fe else "| no family fixed effects", "| Pearson dispersion %.2f" % (m.pearson_chi2 / m.df_resid))
    if fe and len(L) < len(LV): say("levels with no MAG in a mixed family (absorbed by family effects, not estimated):", [NAMES[j] for j in LV if j not in L])
    for i, j in enumerate(L, 1):
        lo, hi = m.conf_int()[i]; say(NAMES[j] + " vs species assigned", "OR %.3f" % math.exp(m.params[i]), "95%% CI %.3f-%.3f" % (math.exp(lo), math.exp(hi)), "p %.2g" % m.pvalues[i])
fit("eu", "st", "EU / strict genes", True); fit("eu", "all", "EU / all genes", False); fit("gu", "st", "GU / strict genes", True)
CLEN = {}
for x in J:
    b = x["bin"]; CLEN[b] = {}; cur = None
    for l in open(R + "step38/genomes/" + b + ".fa"):
        if l[0] == ">": cur = l[1:].split()[0]; CLEN[b][cur] = 0
        else: CLEN[b][cur] += len(l.strip())
IV = collections.defaultdict(list)
for r in csv.DictReader(open(D + "genomad/reps_contigs_summary/reps_contigs_virus_summary.tsv"), delimiter="\t"):
    b, c = r["seq_name"].split("|")[0].split("__", 1)
    IV[(b, c)].append((1, CLEN[b][c]) if r["coordinates"] in ("NA", "") else tuple(map(int, r["coordinates"].split("-"))))
def merged(iv):
    iv = sorted(iv); tot = 0; cs, ce = iv[0]
    for s, e in iv[1:]:
        if s <= ce + 1: ce = max(ce, e)
        else: tot += ce - cs + 1; cs, ce = s, e
    return tot + ce - cs + 1
MB = collections.Counter()
for (b, c), iv in IV.items(): MB[b] += merged(iv)
DIF = [abs(MB[x["bin"]] / x["size"] - x["vir45d"]) for x in J]
say("(6) viral bp fraction with overlapping intervals merged vs Step 45d: max absolute difference %.5f; MAGs differing by > 0.001: %d" % (max(DIF), sum(d > 0.001 for d in DIF)))
out.close()
