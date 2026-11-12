# Step 37d sensitivity: dense vs control geNomad calls, only pairs whose actual contig lengths are within
# 0.8-1.25x of each other. Inputs: results/step37d/selected_contigs.tsv, genomad_by_contig.tsv.
import csv, collections, statistics
D = "/bigdata/stajichlab/lshad003/wf_protein_space/results/step37d/"
def rd(p):
    with open(p) as fh: return list(csv.DictReader(fh, delimiter="\t"))
g = {(r["set"], r["stem"], r["contig"]): r for r in rd(D + "genomad_by_contig.tsv")}
P = collections.defaultdict(dict)
for r in rd(D + "selected_contigs.tsv"): P[r["pair"]][r["set"]] = r
keep = [p for p in P.values() if 0.8 <= int(p["ctrl"]["contig_length"]) / int(p["dense"]["contig_length"]) <= 1.25]
out = open(D + "step37d_matched_pairs.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t); out.write(t + "\n")
say("pairs", len(P), "length-matched pairs (control 0.8-1.25x dense, actual contig length)", len(keep))
for s in ("dense", "ctrl"):
    rows = [g[(s, p[s]["stem"], p[s]["contig"])] for p in keep]; n = len(rows)
    pc = lambda f: "%.1f%%" % (100.0 * sum(1 for r in rows if f(r)) / n)
    say(s, n, "median length", statistics.median(int(p[s]["contig_length"]) for p in keep),
        "top virus", pc(lambda r: r["top_class"] == "virus"), "whole virus", pc(lambda r: r["virus_whole"] != "0"),
        ">= 1 provirus", pc(lambda r: r["n_provirus"] != "0"), "plasmid call", pc(lambda r: r["plasmid_topology"] != "-"),
        "top chromosome", pc(lambda r: r["top_class"] == "chromosome"))
out.close()
