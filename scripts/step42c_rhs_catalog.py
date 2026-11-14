# Step 42c: catalog-wide Step 42b on the strict universe. Are short unknown genes the immediate downstream neighbours of
# RHS/YD-repeat toxin genes? All genes of the 88 metagenomes (Step 41a strict gene tables, results/step41s/genes; K, KWP,
# GU, EU = strict_final reps, anything else "other"), ordered on contigs from the Prodigal headers. Toxin genes = strict-
# class genes whose 95% rep has an included Pfam hit to RHS, RHS_repeat or TEN_YD-shell (results/pfam_hs/*.tblout).
# Downstream = next gene in the direction of transcription. Baselines: all K genes and K genes >= 1000 aa. Units:
# occurrences and unique (focal rep, downstream rep) pairs. Candidate immunity genes only; no function is shown.
import gzip, glob, os, csv, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; O = R + "step42s/"; G41 = R + "step41s/genes/"
NEW = W + "/catalog/by_assembly_new"; OLD = "/bigdata/stajichlab/shared/projects/Herptile/Metagenome/Fecal/Proteins/by_assembly"
S88 = [r["stem"] for r in csv.DictReader(open(W + "/metadata/samples_88_treatment.tsv"), delimiter="\t")]
if len(glob.glob(G41 + "*.tsv.gz")) != len(S88): raise SystemExit("REFUSING: Step 41a strict gene tables incomplete")
os.makedirs(O, exist_ok=True)
if os.path.exists(O + "step42c_rhs_downstream_catalog.txt"): raise SystemExit("REFUSING: output exists")
TOX = {"RHS", "RHS_repeat", "TEN_YD-shell"}; tox = set()
for fn in glob.glob(R + "pfam_hs/*.tblout"):
    for l in open(fn):
        if l[0] == "#": continue
        f = l.split()
        if len(f) > 17 and f[2] in TOX and f[17] != "0": tox.add(f[0])
GR = ("toxin", "K_all", "K_ge1000aa")
S = {g: collections.Counter() for g in GR}; L = {g: collections.Counter() for g in GR}; U = {g: set() for g in GR}
DN = collections.Counter(); TR = set(); miss = 0
def contig(g):
    g.sort()
    for i, (s, e, st, r, c) in enumerate(g):
        aa = (e - s + 1) // 3
        grp = ["toxin"] if r in tox and c != "other" else (["K_all"] + (["K_ge1000aa"] if aa >= 1000 else [])) if c == "K" else []
        if not grp: continue
        if grp[0] == "toxin": TR.add(r)
        j = i + 1 if st == "+" else i - 1
        for k in grp:
            S[k]["focal"] += 1
            if j < 0 or j >= len(g): S[k]["no_downstream_on_contig"] += 1; continue
            s2, e2, st2, r2, c2 = g[j]; same = st2 == st; gap = (s2 - e - 1) if st == "+" else (s - e2 - 1)
            S[k]["has_downstream"] += 1; S[k]["same_strand"] += same
            if same:
                a2 = (e2 - s2 + 1) // 3; S[k]["ss_" + c2] += 1; S[k]["ss_gap_le50"] += gap <= 50; L[k][a2] += 1
                S[k]["ss_le150aa"] += a2 <= 150; U[k].add((r, r2, c2))
                if k == "toxin" and c2 in ("EU", "GU"): DN[(r2, c2)] += 1
for s in S88:
    gm = {}
    with gzip.open(G41 + s + ".tsv.gz", "rt") as fh:
        next(fh)
        for l in fh:
            g, r, c, f = l.rstrip("\n").split("\t"); gm[g] = (r, c)
    p = NEW + "/" + s + ".aa.fa.gz"
    if not os.path.exists(p): p = OLD + "/" + s + ".aa.fa.gz"
    cur, lst = None, []
    with gzip.open(p, "rt") as fh:
        for l in fh:
            if l[0] != ">": continue
            f = l[1:].rstrip("\n").split(" # "); gid = f[0].strip(); c = gid.rsplit("_", 1)[0]
            if c != cur:
                if lst: contig(lst)
                cur, lst = c, []
            x = gm.get(s + "__" + gid)
            if x is None: miss += 1; continue
            lst.append((int(f[1]), int(f[2]), "+" if f[3] == "1" else "-", x[0], x[1]))
    if lst: contig(lst)
    print("done", s, flush=True)
def med(c):
    n = sum(c.values()); want = {(n - 1) // 2, n // 2}; got = []; t = 0
    if not n: return "NA"
    for k in sorted(c):
        for i in range(t, t + c[k]):
            if i in want: got.append(k)
        t += c[k]
        if len(got) == len(want): break
    return sum(got) / len(got)
out = open(O + "step42c_rhs_downstream_catalog.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); out.write(t + "\n")
say("toxin reps with an included RHS, RHS_repeat or TEN_YD-shell hit", len(tox), "| of them seen as strict-class genes", len(TR), "| genes missing from 41a", miss)
say("group", "focal genes", "no downstream gene on contig %", "same-strand downstream % of those with one",
    "same-strand: EU %", "GU %", "KWP %", "K %", "other %", "<= 150 aa %", "gap <= 50 bp %", "median aa", "unique pairs", "unique pairs EU+GU %")
for k in GR:
    x = S[k]; n = x["same_strand"]; p = lambda a, b: "%.2f" % (100.0 * a / b) if b else "NA"
    up = U[k]; uu = sum(1 for t in up if t[2] in ("EU", "GU"))
    say(k, x["focal"], p(x["no_downstream_on_contig"], x["focal"]), p(n, x["has_downstream"]),
        *[p(x["ss_" + c], n) for c in ("EU", "GU", "KWP", "K", "other")], p(x["ss_le150aa"], n), p(x["ss_gap_le50"], n),
        med(L[k]), len(up), p(uu, len(up)))
say("== top 20 unknown downstream reps of toxin genes (occurrences)")
for (r2, c2), v in DN.most_common(20): say(r2, c2, v)
out.close()
