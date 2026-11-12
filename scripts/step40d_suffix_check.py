# Step 40d: effect of stripping GTDB genus suffixes (_A, _B ...) on Step 38a species-cluster winners: clusters with a
# suffixed genus, genus count with full GTDB names vs after merging, and every merged group with its cluster count.
import csv, re, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"
G = {}
for r in csv.DictReader(open(W + "/results/step38/step38a_clusters.tsv"), delimiter="\t"):
    if r["winner"] == "1":
        x = r["gtdb_classification"].split(";"); G[r["species_cluster"]] = x[-2] if len(x) > 1 else "g__"
full = {g for g in G.values() if g != "g__"}
grp = collections.defaultdict(set)
for g in full: grp[re.sub(r"_[A-Z]+$", "", g)].add(g)
print("species clusters", len(G), "| with suffixed genus", sum(1 for g in G.values() if re.search(r"_[A-Z]+$", g)),
      "| genera, full GTDB names", len(full), "| after merging", len(grp))
for b, v in sorted(grp.items()):
    if len(v) > 1: print(b, ",".join(sorted(v)), sum(1 for g in G.values() if g in v), "clusters")
