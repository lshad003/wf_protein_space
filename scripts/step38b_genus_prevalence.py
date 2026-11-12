# Step 38b: genus prevalence among deposit MAGs from the 88 catalog metagenomes only (Step 38a table also holds bins
# from deposit assemblies outside the 88, which are counted and excluded). Bins and froglets per GTDB genus (full name),
# froglet = animal from the design tables; top 15 by froglets and Microbacterium's rank. Prevalence of binned genomes,
# not read abundance.
import csv, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"
AN = {r["stem"]: r["animal"] for r in csv.DictReader(open(W + "/metadata/wf22_design.tsv"), delimiter="\t")}
AN.update({r["stem"]: r["animal"] for r in csv.DictReader(open(W + "/metadata/wf23_wf24_sequenced_metadata.tsv"), delimiter="\t")})
S88 = {r["stem"] for r in csv.DictReader(open(W + "/metadata/samples_88_treatment.tsv"), delimiter="\t")}
B = collections.Counter(); F = collections.defaultdict(set); out = collections.Counter()
for r in csv.DictReader(open(W + "/results/step38/step38a_clusters.tsv"), delimiter="\t"):
    if r["stem"] not in S88: out[r["cohort"]] += 1; continue
    x = r["gtdb_classification"].split(";"); g = x[-2] if len(x) > 1 else "g__"
    B[g] += 1; F[g].add(AN[r["stem"]])
print("bins from the 88", sum(B.values()), "| excluded bins outside the 88 by cohort", dict(out), "| froglets", len(set().union(*F.values())))
rank = sorted(B, key=lambda g: (-len(F[g]), -B[g]))
for i, g in enumerate(rank[:15], 1): print(i, g, "bins", B[g], "froglets", len(F[g]))
for i, g in enumerate(rank, 1):
    if g.startswith("g__Microbacterium"): print("rank", i, g, "bins", B[g], "froglets", len(F[g]))
