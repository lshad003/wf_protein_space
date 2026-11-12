# Step 39g: nucleotide check of element copies. Contigs carrying >= 10 distinct element clusters (as in Step 39d, from
# the Step 37b gene table) are pulled from each sample's MEGAHIT scaffolds (read only) and aligned to the 368 kb
# reference (UHM102.35766__k141_87129) with minimap2 -x asm20 -c, primary alignments only. Per sample: contigs, total
# contig bp, reference bp covered (union over its contigs), identity (sum matches / sum aligned block length), and
# aligned bp on + and - strands. The reference is also in the query set as a self-check. Needs minimap2 on PATH.
import gzip, csv, collections, subprocess, os
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step39/"; G = D + "step39g/"
FEC = "/bigdata/stajichlab/shared/projects/Herptile/Metagenome/Fecal"
S0, C0 = "UHM102.35766", "k141_87129"; GTAB = R + "step37/gene_table.tsv.gz"
os.makedirs(G, exist_ok=True)
E = set()
with gzip.open(GTAB, "rt") as fh:
    ix = {k: i for i, k in enumerate(next(fh).rstrip("\n").split("\t"))}
    for l in fh:
        f = l.rstrip("\n").split("\t")
        if f[0] == S0 and f[1] == C0: E.add(f[ix["rep95"]])
cset = collections.defaultdict(set)
with gzip.open(GTAB, "rt") as fh:
    next(fh)
    for l in fh:
        f = l.rstrip("\n").split("\t")
        if f[ix["rep95"]] in E: cset[(f[0], f[1])].add(f[ix["rep95"]])
want = collections.defaultdict(set)
for (s, c), v in cset.items():
    if len(v) >= 10: want[s].add(c)
QL = {}
with open(G + "ref.fa", "w") as rf, open(G + "query.fa", "w") as qf:
    for s in sorted(want):
        fa = "%s/results/%s/scaffolds/%s_R.fa.gz" % (FEC, s, s)
        if not os.path.exists(fa): print("MISSING", fa); continue
        keep = isref = False
        with gzip.open(fa, "rt") as fh:
            for l in fh:
                if l[0] == ">":
                    c = l[1:].split()[0]; keep = c in want[s]; isref = (s, c) == (S0, C0)
                    if keep: qf.write(">%s__%s\n" % (s, c)); QL["%s__%s" % (s, c)] = 0
                    if isref: rf.write(">ref\n")
                elif keep:
                    qf.write(l); QL["%s__%s" % (s, c)] += len(l.strip())
                    if isref: rf.write(l)
with open(G + "aln.paf", "w") as o:
    subprocess.run(["minimap2", "-x", "asm20", "-c", "-t", "4", G + "ref.fa", G + "query.fa"], stdout=o, check=True)
iv = collections.defaultdict(list); mt = collections.Counter(); bl = collections.Counter(); st = collections.defaultdict(collections.Counter)
RL = 0
for l in open(G + "aln.paf"):
    f = l.rstrip("\n").split("\t")
    if "tp:A:P" not in f[12:]: continue
    s = f[0].split("__")[0]; RL = int(f[6])
    iv[s].append((int(f[7]), int(f[8]))); mt[s] += int(f[9]); bl[s] += int(f[10]); st[s][f[4]] += int(f[10])
def union(v):
    t, e = 0, -1
    for a, b in sorted(v):
        if b > e: t += b - max(a, e); e = b
    return t
P = {}
for l in open(D + "step39d_element_presence.txt"):
    f = l.rstrip("\n").split("\t")
    if len(f) >= 9 and f[0].startswith("UHM"): P[f[0]] = (f[1], f[5])
out = open(D + "step39g_align.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); out.write(t + "\n")
say("reference length", RL, "| query contigs", len(QL), "| samples", len(want))
say("stem", "cohort", "pct_clusters_39d", "contigs", "contig_bp", "ref_bp_covered", "pct_ref", "identity", "aligned_plus", "aligned_minus")
for s in sorted(want, key=lambda s: (P.get(s, ("-",))[0], s)):
    cb = sum(v for k, v in QL.items() if k.split("__")[0] == s); u = union(iv[s])
    say(s, *P.get(s, ("-", "-")), len(want[s]), cb, u, "%.1f" % (100.0 * u / RL) if RL else "NA",
        "%.4f" % (mt[s] / bl[s]) if bl[s] else "NA", st[s]["+"], st[s]["-"])
out.close()
