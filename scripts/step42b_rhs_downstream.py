# Step 42b: are short unknown genes the immediate downstream neighbours of RHS/YD-repeat toxin genes, as expected for
# toxin-immunity pairs? Step 37b gene table (genes on contigs carrying a strict EU member; this is not the whole
# catalog). Toxin genes: 95% rep with an included Pfam hit to RHS, RHS_repeat or TEN_YD-shell (results/pfam_hs/*.tblout).
# Downstream neighbour = next gene in the direction of transcription (next by start on +, previous on -). Baselines: all
# other K genes, and K genes >= 1000 aa (toxin genes are large). Units: occurrences, and unique (focal rep, downstream
# rep) pairs so repeated copies of one locus count once. Candidate immunity genes only; no function is shown.
import gzip, glob, collections, statistics
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; O = R + "step42/"
TOX = {"RHS", "RHS_repeat", "TEN_YD-shell"}; TRUE = {"1", "true", "True", "TRUE", "yes", "Y"}
rows = collections.defaultdict(list); reps = set()
with gzip.open(R + "step37/gene_table.tsv.gz", "rt") as fh:
    ix = {k: i for i, k in enumerate(next(fh).rstrip("\n").split("\t"))}
    for l in fh:
        f = l.rstrip("\n").split("\t"); r = f[ix["rep95"]]
        c = "EU" if f[ix["rep_strict_final_EU"]] in TRUE else f[ix["class"]] if f[ix["class"]] in ("GU", "KWP", "K") else "other"
        s, e = int(f[ix["start"]]), int(f[ix["end"]])
        rows[(f[0], f[1])].append((s, e, f[ix["strand"]], r, c, f[ix["partial"]])); reps.add(r)
tox = set()
for fn in glob.glob(R + "pfam_hs/*.tblout"):
    for l in open(fn):
        if l[0] == "#": continue
        f = l.split()
        if len(f) > 17 and f[2] in TOX and f[17] != "0" and f[0] in reps: tox.add(f[0])
print("contigs", len(rows), "| toxin reps in gene table", len(tox), flush=True)
G = ("toxin", "K_all", "K_ge1000aa")
S = {g: collections.Counter() for g in G}; L = {g: [] for g in G}; U = {g: set() for g in G}; DN = collections.Counter()
for g in rows.values():
    g.sort()
    for i, (s, e, st, r, c, pa) in enumerate(g):
        aa = (e - s + 1) // 3
        grp = ["toxin"] if r in tox else (["K_all"] + (["K_ge1000aa"] if aa >= 1000 else [])) if c == "K" else []
        if not grp: continue
        j = i + 1 if st == "+" else i - 1
        for k in grp:
            S[k]["focal"] += 1
            if j < 0 or j >= len(g): S[k]["no_downstream_on_contig"] += 1; continue
            s2, e2, st2, r2, c2, pa2 = g[j]; same = st2 == st
            gap = (s2 - e - 1) if st == "+" else (s - e2 - 1)
            S[k]["has_downstream"] += 1; S[k]["same_strand"] += same
            if same:
                S[k]["ss_" + c2] += 1; S[k]["ss_gap_le50"] += gap <= 50; L[k].append((e2 - s2 + 1) // 3)
                S[k]["ss_le150aa"] += (e2 - s2 + 1) // 3 <= 150; U[k].add((r, r2, c2))
                if k == "toxin" and c2 in ("EU", "GU"): DN[(r2, c2)] += 1
out = open(O + "step42b_rhs_downstream.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); out.write(t + "\n")
say("group", "focal genes", "no downstream gene on contig %", "same-strand downstream % of those with one",
    "same-strand: EU %", "GU %", "KWP %", "K %", "other %", "<= 150 aa %", "gap <= 50 bp %", "median aa", "unique pairs", "unique pairs EU+GU %")
for k in G:
    x = S[k]; n = x["same_strand"]; p = lambda a, b: "%.2f" % (100.0 * a / b) if b else "NA"
    up = U[k]; uu = sum(1 for t in up if t[2] in ("EU", "GU"))
    say(k, x["focal"], p(x["no_downstream_on_contig"], x["focal"]), p(n, x["has_downstream"]),
        *[p(x["ss_" + c], n) for c in ("EU", "GU", "KWP", "K", "other")], p(x["ss_le150aa"], n), p(x["ss_gap_le50"], n),
        statistics.median(L[k]) if L[k] else "NA", len(up), p(uu, len(up)))
say("== top 20 unknown downstream reps of toxin genes (occurrences)")
for (r2, c2), v in DN.most_common(20): say(r2, c2, v)
out.close()
