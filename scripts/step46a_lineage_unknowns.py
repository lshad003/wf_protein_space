# Step 46a: which lineages carry more EU or GU genes. Inputs: results/step45/step45e_joined.tsv (416 species-representative
# MAGs; strict gene counts st, eu, gu; GTDB r232 classification tax) and results/step45/step45d_mag_table.tsv (size_bp).
# (1) Pooled and median EU, GU and K+KWP shares by phylum and by family (>= 3 MAGs). (2) Nested variance partition of
# logit EU and logit GU share across GTDB ranks (phylum, class, order, family, genus, within genus); an unresolved rank is
# its own group per MAG. Test per rank: share of the variance left after higher ranks, against 1,000 shuffles of shares
# within the parent rank (seed 46). (3) Top 10 MAGs by EU and by GU share. (4) Spearman EU vs GU share and each vs
# genome size. Descriptive; one MAG per species cluster. Output results/step46/step46a_lineage_unknowns.txt.
import csv, os, math, random, statistics, collections
from scipy.stats import spearmanr
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; D = W + "/results/step45/"; O = W + "/results/step46/"
OUT = O + "step46a_lineage_unknowns.txt"
os.makedirs(O, exist_ok=True)
if os.path.exists(OUT): raise SystemExit("REFUSING: " + OUT + " exists")
T = {r["bin"]: r for r in csv.DictReader(open(D + "step45d_mag_table.tsv"), delimiter="\t")}
J = list(csv.DictReader(open(D + "step45e_joined.tsv"), delimiter="\t"))
RK = ("phylum", "class", "order", "family", "genus")
for x in J:
    for k in ("st", "eu", "gu"): x[k] = int(x[k])
    x["kn"] = x["st"] - x["eu"] - x["gu"]; x["size"] = int(T[x["bin"]]["size_bp"])
    t = x["tax"].split(";")
    lab = [t[i] if len(t[i]) > 3 else "unresolved:" + x["bin"] for i in range(1, 6)]
    x["key"] = [tuple(lab[:i + 1]) for i in range(5)]
    x["lab"] = lab; x["sp"] = t[6] if len(t[6]) > 3 else "s__"
    for c in ("eu", "gu"): x["l" + c] = math.log((x[c] + 0.5) / (x["st"] - x[c] + 0.5))
out = open(OUT, "w")
def say(*a):
    s = "\t".join(str(v) for v in a); print(s, flush=True); out.write(s + "\n")
def pct(a, b): return "%.2f" % (100 * a / b)
def table(level, minn):
    G = collections.defaultdict(list)
    for x in J: G[x["key"][level]].append(x)
    rows = [(k, v) for k, v in G.items() if len(v) >= minn and not k[-1].startswith("unresolved")]
    rows.sort(key=lambda kv: -sum(x["eu"] for x in kv[1]) / sum(x["st"] for x in kv[1]))
    say("(1) " + RK[level], "MAGs", "pooled EU %", "pooled GU %", "pooled K+KWP %", "median EU %", "median GU %")
    for k, v in rows:
        st = sum(x["st"] for x in v)
        say(k[-1], len(v), pct(sum(x["eu"] for x in v), st), pct(sum(x["gu"] for x in v), st), pct(sum(x["kn"] for x in v), st),
            "%.2f" % statistics.median(100 * x["eu"] / x["st"] for x in v), "%.2f" % statistics.median(100 * x["gu"] / x["st"] for x in v))
table(0, 1); table(3, 3)
def ss_list(vals):
    g = statistics.fmean(vals); prev = [g] * len(vals); ss = []
    for i in range(5):
        grp = collections.defaultdict(list)
        for v, x in zip(vals, J): grp[x["key"][i]].append(v)
        m = {k: statistics.fmean(v) for k, v in grp.items()}
        cur = [m[x["key"][i]] for x in J]
        ss.append(sum((c - p) ** 2 for c, p in zip(cur, prev))); prev = cur
    ss.append(sum((v - p) ** 2 for v, p in zip(vals, prev)))
    return ss
PAR = []
for i in range(5):
    P = collections.defaultdict(list)
    for j, x in enumerate(J): P[x["key"][i - 1] if i else ()].append(j)
    PAR.append([ix for ix in P.values() if len(ix) > 1])
random.seed(46); NP = 1000; RES = {}
for c in ("leu", "lgu"):
    v = [x[c] for x in J]; ss = ss_list(v); share = [s / sum(ss) for s in ss]
    cond = [ss[i] / sum(ss[i:]) for i in range(5)]; nm = []; pv = []
    for i in range(5):
        hits = 0; acc = 0.0
        for _ in range(NP):
            w = v[:]
            for ix in PAR[i]:
                q = [w[j] for j in ix]; random.shuffle(q)
                for j, val in zip(ix, q): w[j] = val
            s2 = ss_list(w); f = s2[i] / sum(s2[i:]); acc += f; hits += f >= cond[i]
        nm.append(acc / NP); pv.append((hits + 1) / (NP + 1))
    RES[c] = (share, cond, nm, pv)
say("(2) rank", "groups", "groups with >= 2 MAGs", "EU share of total variance", "EU share of variance left at this rank",
    "EU null (shuffled within parent rank)", "EU p", "GU share of total variance", "GU share of variance left at this rank",
    "GU null (shuffled within parent rank)", "GU p")
for i, r in enumerate(RK + ("within genus",)):
    if i < 5:
        C = collections.Counter(x["key"][i] for x in J); row = [r, len(C), sum(1 for k in C if C[k] >= 2)]
        for c in ("leu", "lgu"):
            s, cd, nm, pv = RES[c]; row += ["%.3f" % s[i], "%.3f" % cd[i], "%.3f" % nm[i], "%.3g" % pv[i]]
    else:
        row = [r, len(J), "NA"]
        for c in ("leu", "lgu"): row += ["%.3f" % RES[c][0][5], "NA", "NA", "NA"]
    say(*row)
for c, name in (("eu", "EU"), ("gu", "GU")):
    say("(3) top 10 MAGs by " + name + " share", "bin", name + " %", "other class %", "phylum;family;genus;species")
    for x in sorted(J, key=lambda x: -x[c] / x["st"])[:10]:
        o = "gu" if c == "eu" else "eu"
        say("", x["bin"], pct(x[c], x["st"]), pct(x[o], x["st"]), ";".join([x["lab"][0], x["lab"][3], x["lab"][4], x["sp"]]))
E = [x["eu"] / x["st"] for x in J]; G = [x["gu"] / x["st"] for x in J]; S = [x["size"] for x in J]
for a, b, n in ((E, G, "EU vs GU share"), (E, S, "EU share vs genome size"), (G, S, "GU share vs genome size")):
    r = spearmanr(a, b); say("(4) " + n, "rho %.3f" % r[0], "p %.2g" % r[1], "n %d" % len(a))
out.close()
