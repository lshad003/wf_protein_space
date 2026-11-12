# Step 39d: the 368 kb element (UHM102.35766__k141_87129) across all 88 metagenomes. Element = the 95% clusters (rep95)
# of its genes. Source is the Step 37b gene table, so only EU-carrying contigs are seen. Per metagenome: distinct element
# clusters found, gene occurrences, contigs carrying >= 10 distinct element clusters, and the deposit bin (GTDB genus) of
# each such contig. For UHM102.35766: full assembly header of the element contig (MEGAHIT flag/multi/len), 60-mer end
# overlap (circularity check), and multi= of the element vs the other contigs of its deposit bin (bin.46).
import gzip, glob, os, csv, collections, statistics
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; M = R + "mag_deposit/"; D = R + "step39/"
FEC = "/bigdata/stajichlab/shared/projects/Herptile/Metagenome/Fecal"
S0, C0, BIN0 = "UHM102.35766", "k141_87129", "UHM102.35766_R.bin.46"
GTAB = R + "step37/gene_table.tsv.gz"
meta = {r["stem"]: r for r in csv.DictReader(open(W + "/metadata/samples_88_treatment.tsv"), delimiter="\t")}
E = set()
with gzip.open(GTAB, "rt") as fh:
    ix = {k: i for i, k in enumerate(next(fh).rstrip("\n").split("\t"))}
    for l in fh:
        f = l.rstrip("\n").split("\t")
        if f[0] == S0 and f[1] == C0: E.add(f[ix["rep95"]])
occ = collections.Counter(); found = collections.defaultdict(set)
cset = collections.defaultdict(set); clen = {}
with gzip.open(GTAB, "rt") as fh:
    next(fh)
    for l in fh:
        f = l.rstrip("\n").split("\t"); s, c, r = f[0], f[1], f[ix["rep95"]]
        if r in E:
            occ[s] += 1; found[s].add(r); cset[(s, c)].add(r)
            clen[(s, c)] = max(clen.get((s, c), 0), int(f[ix["end"]]))
BIN = {}
for f in glob.glob(M + "wf22_deposit_fasta/*.fsa.gz"):
    b = os.path.basename(f)[:-len(".fsa.gz")]
    if b.split("_R.bin.")[0] in found:
        with gzip.open(f, "rt") as fh:
            for l in fh:
                if l[0] == ">": BIN[(b.split("_R.bin.")[0], l[1:].split()[0])] = b
for coh in ("wf23", "wf24"):
    for r in csv.DictReader(open(M + "wf2324_fcs/final_ledger_%s.tsv" % coh), delimiter="\t"):
        BIN[(r["bin"].split("_R.bin.")[0], r["contig"])] = r["bin"]
GT = {}
for t in ("wf22_mag1470_table_named.tsv", "wf23_mag_table.tsv", "wf24_mag_table.tsv"):
    for r in csv.DictReader(open(M + t), delimiter="\t"):
        x = r["gtdb_classification"].split(";"); GT[r["bin"]] = x[-2] if len(x) > 1 else "-"
out = open(D + "step39d_element_presence.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); out.write(t + "\n")
say("element 95%% clusters (distinct rep95 on %s__%s)" % (S0, C0), len(E))
say("stem", "cohort", "egg_mass", "treatment", "clusters_found", "pct_of_element", "gene_occurrences",
    "contigs_ge10", "longest_ge10_last_gene_end", "bins_of_ge10_contigs(genus)")
for s in sorted(meta, key=lambda s: (meta[s]["cohort"], s)):
    cs = [c for (t, c), v in cset.items() if t == s and len(v) >= 10]
    bins = sorted({"%s(%s)" % (BIN[(s, c)], GT.get(BIN[(s, c)], "-")) for c in cs if (s, c) in BIN})
    nb = sum(1 for c in cs if (s, c) not in BIN)
    say(s, meta[s]["cohort"], meta[s]["egg_mass"], meta[s]["treatment"], len(found[s]), "%.1f" % (100.0 * len(found[s]) / len(E)), occ[s],
        len(cs), max([clen[(s, c)] for c in cs], default=0), (",".join(bins) or "-") + ("; unbinned %d" % nb if nb else ""))
SC = "%s/results/%s/scaffolds/%s_R.fa.gz" % (FEC, S0, S0)
if not os.path.exists(SC):
    say("ASSEMBLY NOT FOUND:", SC); out.close(); raise SystemExit
hdr, cov, seq, cur = {}, {}, [], None
with gzip.open(SC, "rt") as fh:
    for l in fh:
        if l[0] == ">":
            p = l[1:].split(); cur = p[0]; hdr[cur] = l[1:].strip()
            cov[cur] = next((float(x[6:]) for x in p if x.startswith("multi=")), None)
        elif cur == C0: seq.append(l.strip())
q = "".join(seq)
inbin = []
with gzip.open(M + "wf22_deposit_fasta/%s.fsa.gz" % BIN0, "rt") as fh:
    for l in fh:
        if l[0] == ">": inbin.append(l[1:].split()[0])
oc = [cov[c] for c in inbin if c != C0 and cov.get(c) is not None]
say("element header:", hdr.get(C0, "NOT FOUND"), "| sequence length", len(q), "| element in", BIN0, ":", C0 in inbin)
say("other contigs in %s: %d with multi=, median multi= %s, range %s to %s" % (BIN0, len(oc),
    "%.2f" % statistics.median(oc) if oc else "NA", min(oc, default="NA"), max(oc, default="NA")))
k = 60
say("first 60-mer in last 2 kb:", q[:k] in q[-2000:], "| last 60-mer in first 2 kb:", q[-k:] in q[:2000],
    "| first 60-mer copies elsewhere:", q.count(q[:k]) - 1)
out.close()
