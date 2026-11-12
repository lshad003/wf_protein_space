# Step 37c: (A) adjacency of same-class genes against random order within contig, by class and stratum;
# (B) phage, plasmid and CRISPR Pfam names on contigs by number of EU genes.
import sys, gzip, glob, re, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step37/"
LOG = open(D + "step37c_summary.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); LOG.write(t + "\n"); LOG.flush()
T = collections.defaultdict(list)
with gzip.open(D + "gene_table.tsv.gz", "rt") as fh:
    h = next(fh).rstrip("\n").split("\t")
    if h[:6] != ["stem", "contig", "gene", "start", "end", "strand"] or h[10:12] != ["rep95", "class"]:
        raise SystemExit("ABORT: gene_table header")
    for l in fh:
        f = l.rstrip("\n").split("\t")
        T[(f[0], f[1])].append((int(f[2]), int(f[4]) - int(f[3]) + 1, sys.intern(f[10]), sys.intern(f[11]), int(f[4])))
ng = sum(len(v) for v in T.values())
say("contigs", len(T), "genes", ng)
if ng != 7327843 or len(T) != 154120: raise SystemExit("ABORT: gene_table counts")
LAB = {"EU": lambda x: x[3] == "EU", "GU": lambda x: x[3] == "GU", "KWP": lambda x: x[3] == "KWP",
       "K": lambda x: x[3] == "K", "EU_lt300nt": lambda x: x[3] == "EU" and x[1] < 300,
       "K_lt300nt": lambda x: x[3] == "K" and x[1] < 300}
def ebin(k): return "1" if k == 1 else ("2-4" if k < 5 else ("5-9" if k < 10 else ">=10"))
def lbin(L): return "<50kb" if L < 50000 else ("50-200kb" if L < 200000 else ">=200kb")
obs, exp, nct = collections.Counter(), collections.Counter(), collections.Counter()
for g in T.values():
    n = len(g); keu = sum(x[3] == "EU" for x in g)
    strata = ("all", "EU_genes " + ebin(keu), "length " + lbin(g[-1][4]))
    for lab, fn in LAB.items():
        e = [fn(x) for x in g]; k = sum(e)
        for st in strata: nct[(lab, st)] += 1
        if n < 2 or k < 2: continue
        o = sum(1 for i in range(n - 1) if e[i] and e[i + 1])
        for st in strata: obs[(lab, st)] += o; exp[(lab, st)] += k * (k - 1) / n
say("== A. adjacent same-label pairs vs random order within contig: label, stratum, contigs, observed, expected, ratio")
with open(D + "step37c_adjacency_by_class.tsv", "w") as o:
    o.write("label\tstratum\tcontigs\tobserved\texpected\tratio\n")
    for lab in LAB:
        for st in sorted({s for l, s in nct if l == lab}):
            E = exp[(lab, st)]; r = "%.3f" % (obs[(lab, st)] / E) if E else "NA"
            row = (lab, st, nct[(lab, st)], obs[(lab, st)], "%.1f" % E, r); o.write("\t".join(map(str, row)) + "\n"); say(*row)
reps = {x[2] for g in T.values() for x in g}
pf = collections.defaultdict(set); files = glob.glob(R + "pfam_hs/*.tblout")
for p in files:
    with open(p) as fh:
        for l in fh:
            if l[0] == "#": continue
            x = l.split(None, 4)
            if x[0] in reps: pf[x[0]].add(x[2])
kreps = {x[2] for g in T.values() for x in g if x[3] == "K"}
kh = sum(1 for r in kreps if r in pf)
say("Pfam tblout files", len(files), "reps with a Pfam hit", len(pf), "K reps with a hit", kh, "of", len(kreps))
if kh < 0.95 * len(kreps): raise SystemExit("ABORT: K reps without Pfam hits; check tblout columns")
CAT = [("packaging_structural", re.compile(r"Terminase|portal|capsid|Phage_cap|Caudo|Phage_tail|Phage_sheath|Baseplate", re.I)),
       ("other_Phage_named", re.compile(r"^Phage_(?!int)")),
       ("integrase_recombinase", re.compile(r"Phage_int|Recombinase|Resolvase")),
       ("plasmid_rep_conjugation", re.compile(r"^Rep_|^RepA|^RepL|Replicase|Relaxase|MobA_MobL|TrwC|^Tra[A-Z]|^Trb")),
       ("CRISPR_Cas", re.compile(r"CRISPR|^Cas_"))]
def cats(r):
    nm = pf.get(r, ())
    return [c for c, rx in CAT if any(rx.search(m) for m in nm)]
cg, cc, ng2, nc2, Ls = (collections.Counter() for _ in range(5)); top = []
for (s, c), g in T.items():
    keu = sum(x[3] == "EU" for x in g); b = ebin(keu); found = collections.Counter()
    for x in g:
        for k in cats(x[2]): found[k] += 1
    nc2[b] += 1; ng2[b] += len(g); Ls[b] += g[-1][4]
    for k, v in found.items(): cg[(b, k)] += v; cc[(b, k)] += 1
    if keu >= 10: top.append((keu, len(g), g[-1][4], s, c) + tuple(found[k] for k, _ in CAT))
say("== B. per EU bin: contigs, mean last gene end (bp), genes; then per category: genes per 1,000 genes, % contigs with >= 1")
for b in ("1", "2-4", "5-9", ">=10"):
    if not nc2[b]: continue
    say(b, nc2[b], int(Ls[b] / nc2[b]), ng2[b], *["%s %.2f %.2f" % (k, 1000.0 * cg[(b, k)] / ng2[b], 100.0 * cc[(b, k)] / nc2[b]) for k, _ in CAT])
top.sort(key=lambda r: (-r[0], r[3], r[4]))
with open(D + "step37c_eu_dense_contigs.tsv", "w") as o:
    o.write("n_EU\tn_genes\tlast_gene_end\tstem\tcontig\t" + "\t".join(k for k, _ in CAT) + "\n")
    for r in top: o.write("\t".join(map(str, r)) + "\n")
say("== top 25 contigs with >= 10 EU genes: n_EU, n_genes, last_gene_end, stem, contig, " + ", ".join(k for k, _ in CAT))
for r in top[:25]: say(*r)
LOG.close()
