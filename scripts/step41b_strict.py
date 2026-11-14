# Pairs in this variant: counted only when both adjacent genes belong to strict reps (gene order keeps every gene).
# Family class in this variant: most common strict class among member genes; other only if none.
# STRICT VARIANT (2026-11-12): K, KWP, GU limited to strict_final 1 reps (the 1,359,273-rep catalog); outputs in *s/ folders.
# Step 41b: whole-catalog conserved neighbourhoods. All 40,257,962 genes in the 88 metagenomes, ordered on their contigs
# from the Prodigal headers (catalog/by_assembly_new, else Jason's Fecal/Proteins/by_assembly, read only), each labelled
# with its 50% family (Step 41a). Unit = unordered pair of adjacent 50% families. Family class = most common class of
# its member genes (K, KWP, GU, EU, other). Pass 1: metagenomes per pair, family class counts, and (Patrick Q5 at 50%)
# how many strict EU reps share a 50% family with K genes. Pass 2, pairs in >= 2 metagenomes: froglets, species
# clusters (Step 38a) and genera (full GTDB name of the cluster winner; unassigned g__ not counted) of binned
# occurrences. Tier per pair: one_froglet; unbinned; one_species; multi_species; multi_genus (>= 2 genera each with
# >= 2 froglets). Adjacency is not an operon and conservation is not function.
import gzip, glob, os, csv, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; M = R + "mag_deposit/"; O = R + "step41s/"
NEW = W + "/catalog/by_assembly_new"; OLD = "/bigdata/stajichlab/shared/projects/Herptile/Metagenome/Fecal/Proteins/by_assembly"
def tsv(p): return csv.DictReader(open(p), delimiter="\t")
AN = {r["stem"]: r["animal"] for r in tsv(W + "/metadata/wf22_design.tsv")}
AN.update({r["stem"]: r["animal"] for r in tsv(W + "/metadata/wf23_wf24_sequenced_metadata.tsv")})
S = [r["stem"] for r in tsv(W + "/metadata/samples_88_treatment.tsv")]
AI = {a: i for i, a in enumerate(sorted({AN[s] for s in S}))}
SPC, GW = {}, {}
for r in tsv(R + "step38/step38a_clusters.tsv"):
    SPC[r["bin"]] = r["species_cluster"]
    if r["winner"] == "1":
        x = r["gtdb_classification"].split(";"); GW[r["species_cluster"]] = x[-2] if len(x) > 1 else "g__"
SI = {c: i for i, c in enumerate(sorted(set(SPC.values())))}
GN = sorted(set(GW.values()) - {"g__"}); GI = {g: i for i, g in enumerate(GN)}
SG = {SI[c]: GI.get(GW.get(c, "g__"), -1) for c in SI}
BIN = {}
for f in glob.glob(M + "wf22_deposit_fasta/*.fsa.gz"):
    b = os.path.basename(f)[:-len(".fsa.gz")]; s = b.split("_R.bin.")[0]
    if b in SPC:
        with gzip.open(f, "rt") as fh:
            for l in fh:
                if l[0] == ">": BIN[(s, l[1:].split()[0])] = SI[SPC[b]]
for coh in ("wf23", "wf24"):
    for r in tsv(M + "wf2324_fcs/final_ledger_%s.tsv" % coh):
        if r["bin"] in SPC: BIN[(r["bin"].split("_R.bin.")[0], r["contig"])] = SI[SPC[r["bin"]]]
CLS = ("K", "KWP", "GU", "EU", "other"); CI = {c: i for i, c in enumerate(CLS)}
FID, FNAME, FCL = {}, [], []; EUF = collections.defaultdict(set); NF = 1 << 22; miss = collections.Counter()
print("samples", len(S), "| froglets", len(AI), "| species clusters", len(SI), "| genera", len(GN), "| binned contigs", len(BIN), flush=True)
def contigs(s, first):
    gm = {}
    with gzip.open(O + "genes/" + s + ".tsv.gz", "rt") as fh:
        next(fh)
        for l in fh:
            g, r, c, f = l.rstrip("\n").split("\t"); i = FID.get(f)
            if i is None: i = FID[f] = len(FNAME); FNAME.append(f); FCL.append([0] * 5)
            gm[g] = (i, c != "other")
            if first:
                FCL[i][CI[c]] += 1
                if c == "EU": EUF[i].add(r)
    p = NEW + "/" + s + ".aa.fa.gz"
    if not os.path.exists(p): p = OLD + "/" + s + ".aa.fa.gz"
    cur, lst = None, []
    with gzip.open(p, "rt") as fh:
        for l in fh:
            if l[0] != ">": continue
            f = l[1:].rstrip("\n").split(" # "); gid = f[0].strip(); c, n = gid.rsplit("_", 1)
            if c != cur:
                if cur is not None: yield cur, lst
                cur, lst = c, []
            i = gm.get(s + "__" + gid)
            if i is None: miss[s] += 1; continue
            lst.append((int(n), f[3] == "1", i[0], i[1]))
    if cur is not None: yield cur, lst
def pairs(lst):
    lst.sort()
    for (n1, s1, a, k1), (n2, s2, b, k2) in zip(lst, lst[1:]):
        if not (k1 and k2): continue
        yield (a * NF + b) if a <= b else (b * NF + a), s1 == s2
SC = collections.Counter()
for s in S:
    seen = set()
    for c, lst in contigs(s, True):
        for k, _ in pairs(lst): seen.add(k)
    for k in seen: SC[k] += 1
print("pass 1 done | distinct adjacent family pairs", len(SC), "| genes missing from 41a", sum(miss.values()), flush=True)
FC = [max(range(4), key=lambda j: v[j]) if any(v[:4]) else 4 for v in FCL]
def cat(k): return "-".join(sorted((CLS[FC[k // NF]], CLS[FC[k % NF]])))
TOT = collections.Counter(); GE2 = collections.Counter()
for k, v in SC.items(): x = cat(k); TOT[x] += 1; GE2[x] += v >= 2
C = {k for k, v in SC.items() if v >= 2}; del SC
D = {}
for s in S:
    ab = 1 << AI[AN[s]]
    for c, lst in contigs(s, False):
        sp = BIN.get((s, c))
        for k, same in pairs(lst):
            if k not in C: continue
            r = D.get(k)
            if r is None: r = D[k] = [0, set(), {}, 0, 0, 0]
            r[0] |= ab; r[3] += same; r[4] += 1
            if sp is not None:
                r[5] += 1; r[1].add(sp); g = SG[sp]
                if g >= 0: r[2][g] = r[2].get(g, 0) | ab
def pc(x): return bin(x).count("1")
def tier(r):
    if pc(r[0]) == 1: return "one_froglet"
    if r[5] == 0: return "unbinned"
    if len(r[1]) <= 1: return "one_species"
    return "multi_genus" if sum(1 for m in r[2].values() if pc(m) >= 2) >= 2 else "multi_species"
TI = ("one_froglet", "unbinned", "one_species", "multi_species", "multi_genus")
T = collections.defaultdict(collections.Counter)
out = open(O + "step41b_summary.txt", "w"); og = gzip.open(O + "step41b_pairs_ge2.tsv.gz", "wt")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); out.write(t + "\n")
og.write("famA\tfamB\tcategory\tfroglets\toccurrences\tsame_strand_frac\tbinned\tspecies\tgenera_ge2f\ttier\tgenera\n")
for k, r in D.items():
    x = cat(k); t = tier(r); T[x][t] += 1; g2 = [GN[g] for g, m in r[2].items() if pc(m) >= 2]
    og.write("%s\t%s\t%s\t%d\t%d\t%.2f\t%d\t%d\t%d\t%s\t%s\n" % (FNAME[k // NF], FNAME[k % NF], x, pc(r[0]), r[4], r[3] / r[4], r[5], len(r[1]), len(g2), t, ",".join(sorted(g2)) or "-"))
og.close()
eu = [i for i in EUF]; mixed = [i for i in eu if FCL[i][0] > 0]
say("Patrick Q5 at 50%: strict EU reps", sum(len(EUF[i]) for i in eu), "| in families that also hold K genes", sum(len(EUF[i]) for i in mixed),
    "| families with EU genes", len(eu), "| of them with K genes", len(mixed))
say("category", "distinct pairs", "in >= 2 metagenomes", *["%s %%" % t for t in TI])
for x in sorted(TOT, key=lambda x: -TOT[x]):
    n = sum(T[x].values()); say(x, TOT[x], GE2[x], *["%.2f" % (100.0 * T[x][t] / n) if n else "NA" for t in TI])
out.close()
