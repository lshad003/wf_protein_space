# Step 47c: assembly status of the Step 47a pairs, from the Step 47b search. Question: when a gene gets no reads in a
# froglet that carries the species, does the froglet's assembly hold the same gene, a homolog, or nothing?
# Status per pair, in this order: (0) a member of the rep's 95% cluster is assembled in the froglet (Step 47a);
#   otherwise the best hit outside that cluster among hits that cover >= 80% of the shorter protein: (1) >= 95% identity
#   (the same gene as a fragment or in another cluster), (2) 90 to 95%, (3) 70 to 90%, (4) 50 to 70%; (5) only weaker or
#   partial hits (E <= 1e-3); (6) no hit = not recovered. Close homolog = 70 to 95% (statuses 2 and 3); 50% and 90% are
#   the sensitivity cuts. Coverage = aligned span / length of the shorter of query and target. These rules were fixed
#   before the hits were read.
# Not recovered is not absent. Every undetected row is read against the detected rows of the same stratum, which are
#   genes known to be present (the recovery control). Detected pairs are a random sample (10% of EU, GU and KWP, 2% of K
#   half B; Step 47a); undetected pairs are all pairs. Background = share of pairs with any hit outside the cluster at
#   70 to 95% identity and >= 80% coverage, whatever the status (paralogs and related genes).
# Tables: (0) checks; (1) all binned cells; (2) K-marker groups; (3) expected reads; (4) >= 100 expected reads by K-marker
#   group; (5) recovery control from every pair of the frame (results/step47/step47a_counts.tsv.gz); (6) where the best
#   hit sits; (7) per MAG.
# Outputs results/step47/step47c_assembly_status.txt and results/step47/step47c_pair_status.tsv.gz. Descriptive.
import os, gzip, csv, collections
import numpy as np
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; O = R + "step47/"
CLU = R + "step38/step38a_clusters.tsv"; GEN = R + "step38/genomes/"; OUT = O + "step47c_assembly_status.txt"
if os.path.exists(OUT): raise SystemExit("REFUSING: " + OUT + " exists")
for p in (O + "pairs_searched.tsv.gz", O + "step47a_counts.tsv.gz", O + "targets.tsv", O + "step47b_done.txt", CLU, R + "clusters_95_n88.tsv"):
    if not os.path.exists(p): raise SystemExit("ABORT: missing " + p)
TG = [l.rstrip("\n").split("\t") for l in open(O + "targets.tsv")]; done = open(O + "step47b_done.txt").read().strip(); STF = {}
if done != "froglets searched: %d of %d" % (len(TG), len(TG)): raise SystemExit("ABORT: Step 47b is not complete (" + done + ")")
for f, files in TG:
    if not os.path.exists(O + "hits/" + f + ".tsv"): raise SystemExit("ABORT: no hits file for " + f)
    for p in files.split(" "): STF[os.path.basename(p)[:-len(".aa.fa.gz")]] = f
P = list(csv.DictReader(gzip.open(O + "pairs_searched.tsv.gz", "rt"), delimiter="\t")); n = len(P)
PI = {(p["rep"], p["froglet"]): i for i, p in enumerate(P)}; need = {p["rep"] for p in P}; M2R = {}
if len(PI) != n: raise SystemExit("ABORT: a rep x froglet pair occurs twice")
with open(R + "clusters_95_n88.tsv") as fh:
    for l in fh:
        r, m = l.rstrip("\n").split("\t")
        if r in need: M2R[m] = r
SC = {}; CTA = {}
def contigs(p):
    with open(p, "rb") as fh: return [x.split(None, 1)[0].decode() for x in fh.read().split(b">")[1:]]
for r in csv.DictReader(open(CLU), delimiter="\t"):
    SC[r["bin"]] = r["species_cluster"]
    if r["stem"] in STF:
        for c in contigs(GEN + r["genome"]): CTA[(r["stem"], c)] = r["bin"]
SELF = [0] * n; ANY = [0] * n; BG = [0] * n; BID = [-1.0] * n; BQ = [0.0] * n; BT = [""] * n; nh = 0; orphan = 0
for f, files in TG:
    with open(O + "hits/" + f + ".tsv") as fh:
        for l in fh:
            q, t, pid, aln, qs, qe, ql, ts, te, tl, ev, bits = l.rstrip("\n").split("\t"); i = PI.get((q, f)); nh += 1
            if i is None: orphan += 1; continue
            if M2R.get(t) == q: SELF[i] = 1; continue
            ANY[i] = 1; pid = float(pid); ql = int(ql); tl = int(tl); cq = (int(qe) - int(qs) + 1) / ql
            cs = cq if ql <= tl else (int(te) - int(ts) + 1) / tl
            if cs < 0.8: continue
            if 70 <= pid < 95: BG[i] = 1
            if pid > BID[i]: BID[i] = pid; BQ[i] = cq; BT[i] = t
def status(i):
    if P[i]["cluster_assembled"] != "0": return 0
    b = BID[i]
    return 1 if b >= 95 else 2 if b >= 90 else 3 if b >= 70 else 4 if b >= 50 else 5 if ANY[i] else 6
def where(i):
    s, g = BT[i].split("__", 1); b = CTA.get((s, g.rsplit("_", 1)[0]))
    return "unbinned contig" if b is None else "MAG of the same species cluster" if SC[b] == SC[P[i]["mag"]] else "another MAG"
ST = [status(i) for i in range(n)]; LOG = []
def say(*a):
    t = "\t".join(str(v) for v in a); print(t, flush=True); LOG.append(t + "\n")
def pc(x, y): return "%.2f" % (100 * x / y) if y else "NA"
CL = ("EU", "GU", "KWP", "K"); CN = {"EU": "EU", "GU": "GU", "KWP": "KWP", "K": "K (half B)"}; RD = (("0", "undetected"), ("1", "detected (sample)"))
GN = ("markers missed < 1%", "markers missed 1 to 20%", "markers missed >= 20%"); GI = {"0": 0, "1": 1, "2": 1, "3": 2}; EN = ("10 to 30", "30 to 100", ">= 100")
SN = ("same 95% cluster assembled", "outside the cluster >= 95%", "90 to 95%", "70 to 90%", "50 to 70%", "weaker or partial hit only", "no hit (not recovered)")
say("(0) checks", "pairs", n, "hit lines", nh, "hit lines of unknown queries", orphan, "| cluster assembled", sum(1 for s in ST if s == 0),
    "of which the search found a member", sum(1 for i in range(n) if ST[i] == 0 and SELF[i]), "| cluster not assembled but a member was hit", sum(1 for i in range(n) if ST[i] and SELF[i]))
T = collections.Counter(); B = collections.Counter(); QC = collections.Counter()
for i, p in enumerate(P):
    for lab in ("all binned cells", GN[GI[p["marker_bin"]]], "E " + EN[int(p["expected_bin"])], ("D " if p["expected_bin"] == "2" else "X ") + GN[GI[p["marker_bin"]]]):
        k = (lab, p["class"], p["detected"]); T[k + (ST[i],)] += 1; B[k] += BG[i]; QC[k] += ST[i] in (2, 3) and BQ[i] >= 0.8
HD = ("class", "reads", "pairs searched") + SN + ("% cluster assembled", "% outside the cluster >= 95%", "% close homolog (70 to 95%)", "% 50 to 70%", "% weaker or partial",
      "% no hit", "close homologs covering >= 80% of the query", "background: % with any hit outside the cluster at 70 to 95%")
def table(title, labs):
    say(title, *HD)
    for lab in labs:
        for c in CL:
            for d, dn in RD:
                k = (lab, c, d); v = [T[k + (s,)] for s in range(7)]; m = sum(v)
                say(lab[2:] if lab[:2] in ("E ", "D ") else lab, CN[c], dn, m, *v, pc(v[0], m), pc(v[1], m), pc(v[2] + v[3], m), pc(v[4], m), pc(v[5], m), pc(v[6], m), QC[k], pc(B[k], m))
table("(1) cells", ("all binned cells",)); table("(2) K-marker groups", GN); table("(3) expected reads, all binned cells", tuple("E " + e for e in EN))
table("(4) >= 100 expected reads, by K-marker group", tuple("D " + g for g in GN))
A = collections.Counter()
for r in csv.DictReader(gzip.open(O + "step47a_counts.tsv.gz", "rt"), delimiter="\t"):
    k = (GI[r["marker_bin"]], int(r["expected_bin"]), r["class"], r["detected"]); A[k + ("n",)] += int(r["pairs"]); A[k + ("a",)] += int(r["pairs"]) * (r["cluster_assembled"] != "0")
say("(5) recovery control, every pair of the frame", "expected reads", "class", "detected pairs", "same 95% cluster assembled", "% assembled", "undetected pairs", "same 95% cluster assembled", "% assembled")
for g in range(3):
    for e in range(3):
        for c in CL:
            k = (g, e, c); say(GN[g], EN[e], CN[c], A[k + ("1", "n")], A[k + ("1", "a")], pc(A[k + ("1", "a")], A[k + ("1", "n")]), A[k + ("0", "n")], A[k + ("0", "a")], pc(A[k + ("0", "a")], A[k + ("0", "n")]))
LC = ("MAG of the same species cluster", "another MAG", "unbinned contig"); L = collections.Counter(); LB = ("outside the cluster >= 95%", "close homolog (70 to 95%)", "50 to 70%")
for i, p in enumerate(P):
    if 1 <= ST[i] <= 4: L[(p["detected"], p["class"], 0 if ST[i] == 1 else 1 if ST[i] < 4 else 2, where(i))] += 1
say("(6) where the best hit outside the cluster sits", "class", "best hit", "pairs", *LC)
for d, dn in RD:
    for c in CL:
        for b in range(3):
            v = [L[(d, c, b, x)] for x in LC]; say(dn, CN[c], LB[b], sum(v), *v)
PM = collections.defaultdict(lambda: [0, 0, 0])
for i, p in enumerate(P):
    if p["detected"] == "0" and ST[i]:
        v = PM[(p["class"], p["mag"])]; v[0] += 1; v[1] += ST[i] == 6; v[2] += ST[i] in (2, 3)
say("(7) per MAG, undetected pairs without the cluster assembled", "MAGs with >= 20 such pairs", "pairs in them", "% no hit: median", "quartiles", "% close homolog: median", "quartiles",
    "MAGs with >= 50% no hit", "MAGs with >= 10% close homolog")
for c in CL:
    v = [x for (cc, b), x in PM.items() if cc == c and x[0] >= 20]
    if not v: say(CN[c], 0); continue
    a = np.array([100 * x[1] / x[0] for x in v]); h = np.array([100 * x[2] / x[0] for x in v])
    say(CN[c], len(v), sum(x[0] for x in v), "%.1f" % np.median(a), "%.1f to %.1f" % tuple(np.percentile(a, [25, 75])), "%.1f" % np.median(h), "%.1f to %.1f" % tuple(np.percentile(h, [25, 75])),
        int((a >= 50).sum()), int((h >= 10).sum()))
with gzip.open(O + "step47c_pair_status.tsv.gz", "wt") as fh:
    fh.write("rep\tclass\tmag\tfroglet\tmarker_bin\texpected_bin\tdetected\tcluster_assembled\tstatus\tbest_identity\tbest_query_coverage\tbest_target\tbest_target_location\tbackground_hit\tmember_hit\n")
    for i, p in enumerate(P):
        h = BID[i] >= 0
        fh.write("\t".join([p["rep"], p["class"], p["mag"], p["froglet"], p["marker_bin"], p["expected_bin"], p["detected"], p["cluster_assembled"], str(ST[i]), "%.1f" % BID[i] if h else "NA",
                            "%.3f" % BQ[i] if h else "NA", BT[i] if h else "NA", where(i) if h else "NA", str(BG[i]), str(SELF[i])]) + "\n")
with open(OUT, "w") as fh: fh.writelines(LOG)
