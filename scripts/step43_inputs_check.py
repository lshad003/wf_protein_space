# Step 43 input check: proteins in the per-sample Prodigal files for the 88 metagenomes (catalog/by_assembly_new, else
# Jason's Fecal/Proteins/by_assembly, read only) vs members in clusters_95_n88.tsv. Equal totals mean every predicted
# protein is in the catalog and inherits its 95% representative's annotation.
import gzip, os, csv
W = "/bigdata/stajichlab/lshad003/wf_protein_space"
NEW = W + "/catalog/by_assembly_new"; OLD = "/bigdata/stajichlab/shared/projects/Herptile/Metagenome/Fecal/Proteins/by_assembly"
S = [r["stem"] for r in csv.DictReader(open(W + "/metadata/samples_88_treatment.tsv"), delimiter="\t")]
tot, src = 0, {"new": 0, "old": 0, "missing": 0}
for s in S:
    p = NEW + "/" + s + ".aa.fa.gz"
    if os.path.exists(p): src["new"] += 1
    else:
        p = OLD + "/" + s + ".aa.fa.gz"
        if not os.path.exists(p): src["missing"] += 1; print("MISSING", s); continue
        src["old"] += 1
    with gzip.open(p, "rt") as fh: tot += sum(1 for l in fh if l[0] == ">")
print("samples", len(S), src, "| proteins in Prodigal files", tot, flush=True)
with open(W + "/results/clusters_95_n88.tsv") as fh: m = sum(1 for _ in fh)
print("members in clusters_95_n88.tsv", m, "| equal:", m == tot)
