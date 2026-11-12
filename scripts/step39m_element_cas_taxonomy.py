# Step 39m: taxonomic affinity of the element's genes from eggNOG-mapper 2.1.9 (results/eggnog2/*.emapper.annotations).
# Element = genes on UHM102.35766__k141_87129 (Step 37b gene table). Cas genes = element genes whose included Pfam hits
# (results/pfam_hs/*.tblout) or eggNOG Preferred_name/Description mention Cas/CRISPR/Cse. Per Cas gene: position,
# strand, length, Pfam, Preferred_name, max_annot_lvl, seed ortholog (its NCBI taxid prefix names the closest eggNOG
# sequence's organism). Also the max_annot_lvl distribution over all eggNOG-annotated element genes. Affinity only;
# it does not say which bacterium carries the element.
import gzip, glob, re, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step39/"
S0, C0 = "UHM102.35766", "k141_87129"; CAS = re.compile(r"(^|[\s,(/])(cas\d|cas[a-e]\b|cas_|cse\d|csy|crispr)", re.I)
G = []
with gzip.open(R + "step37/gene_table.tsv.gz", "rt") as fh:
    ix = {k: i for i, k in enumerate(next(fh).rstrip("\n").split("\t"))}
    for l in fh:
        f = l.rstrip("\n").split("\t")
        if f[0] == S0 and f[1] == C0: G.append((int(f[ix["start"]]), int(f[ix["end"]]), f[ix["strand"]], f[ix["rep95"]], f[ix["class"]]))
reps = {g[3] for g in G}; PF = collections.defaultdict(set); EM = {}
for fn in glob.glob(R + "pfam_hs/*.tblout"):
    for l in open(fn):
        if l[0] != "#":
            f = l.split()
            if len(f) > 17 and f[0] in reps and f[17] != "0": PF[f[0]].add(f[2])
for fn in glob.glob(R + "eggnog2/*.emapper.annotations"):
    hd = None
    for l in open(fn):
        if l.startswith("#query"): hd = {k: i for i, k in enumerate(l[1:].rstrip("\n").split("\t"))}; continue
        if l[0] == "#" or hd is None: continue
        f = l.rstrip("\n").split("\t")
        if f[0] in reps: EM[f[0]] = {k: f[i] for k, i in hd.items() if i < len(f)}
out = open(D + "step39m_element_cas_taxonomy.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); out.write(t + "\n")
say("element genes", len(G), "| distinct 95% reps", len(reps), "| with eggNOG annotation", len(EM), "| with Pfam", len(PF))
say("== Cas genes: start, strand, aa, class, rep95, Pfam, Preferred_name, max_annot_lvl, seed_ortholog, Description")
for s, e, st, r, c in sorted(G):
    m = EM.get(r, {}); txt = " ".join(PF.get(r, set())) + " " + m.get("Preferred_name", "") + " " + m.get("Description", "")
    if CAS.search(txt):
        say(s, st, (e - s + 1) // 3 - 1, c, r, ",".join(sorted(PF.get(r, set()))) or "-", m.get("Preferred_name", "-"),
            m.get("max_annot_lvl", "-"), m.get("seed_ortholog", "-"), m.get("Description", "-")[:80])
say("== max_annot_lvl over eggNOG-annotated element genes")
for k, v in collections.Counter(EM[r].get("max_annot_lvl", "-") for r in EM).most_common(12): say(k, v)
say("== every gene 195,000 to 210,000 bp: start, end, strand, aa, class, rep95, Pfam, Preferred_name, Description")
for s, e, st, r, c in sorted(G):
    if 195000 <= s <= 210000:
        m = EM.get(r, {}); say(s, e, st, (e - s + 1) // 3 - 1, c, r, ",".join(sorted(PF.get(r, set()))) or "-", m.get("Preferred_name", "-"), m.get("Description", "-")[:60])
out.close()
