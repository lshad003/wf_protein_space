# Step 37a: class of each neighbour in the Step 36 windows (within 2 genes, same strand).
# Input: results/step36/member_windows.tsv. Outputs: results/step37/.
import csv, os, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"
SRC = W + "/results/step36/member_windows.tsv"
OUT = W + "/results/step37/"
os.makedirs(OUT, exist_ok=True)
rows = collections.Counter()
members = collections.defaultdict(set)
eu_any = collections.defaultdict(set)
eu_adj = collections.defaultdict(set)
same = collections.Counter()
animals = collections.defaultdict(set)
contigs = collections.defaultdict(set)
with open(SRC) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        run, off, c, m = r["run"], int(r["offset"]), r["neighbour_class"], r["member"]
        rows[(run, off, c)] += 1
        members[run].add(m)
        if c != "EU":
            continue
        eu_any[run].add(m)
        if abs(off) == 1:
            eu_adj[run].add(m)
        if not run.startswith("EU"):
            continue
        if r["rep95"] == r["neighbour_rep95"]:
            same[run] += 1
            continue
        stem, gene = m.split("__", 1)
        key = (run,) + tuple(sorted((r["rep95"], r["neighbour_rep95"])))
        animals[key].add(stem.split(".")[0])
        contigs[key].add(stem + "__" + gene.rsplit("_", 1)[0])
tot = collections.Counter()
adj = collections.Counter()
adjtot = collections.Counter()
for (run, off, c), n in rows.items():
    tot[(run, off)] += n
    if abs(off) == 1:
        adj[(run, c)] += n
        adjtot[run] += n
with open(OUT + "window_neighbour_classes.tsv", "w") as o:
    o.write("run\toffset\tneighbour_class\trows\tshare_of_offset\n")
    for (run, off, c), n in sorted(rows.items()):
        o.write("%s\t%d\t%s\t%d\t%.4f\n" % (run, off, c, n, n / tot[(run, off)]))
with open(OUT + "eu_eu_pairs.tsv", "w") as o:
    o.write("run\trep_a\trep_b\tn_animals\tn_contigs\n")
    for k in sorted(animals, key=lambda k: (-len(animals[k]), k)):
        o.write("%s\t%s\t%s\t%d\t%d\n" % (k + (len(animals[k]), len(contigs[k]))))
print("run\tmembers_with_neighbour\twith_EU_within_2\tpct\twith_EU_adjacent\tpct")
for run in sorted(members):
    n, a, b = len(members[run]), len(eu_any[run]), len(eu_adj[run])
    print("%s\t%d\t%d\t%.2f\t%d\t%.2f" % (run, n, a, 100.0 * a / n, b, 100.0 * b / n))
print("\nrun\tneighbour_class\tadjacent_rows\tpct")
for (run, c), n in sorted(adj.items()):
    print("%s\t%s\t%d\t%.2f" % (run, c, n, 100.0 * n / adjtot[run]))
print("\nrun\tEU_EU_pairs\tin_2+_animals\tin_5+\tin_10+\tsame_cluster_rows")
for run in sorted(set(k[0] for k in animals)):
    v = [len(animals[k]) for k in animals if k[0] == run]
    print("%s\t%d\t%d\t%d\t%d\t%d" % (run, len(v), sum(x >= 2 for x in v),
          sum(x >= 5 for x in v), sum(x >= 10 for x in v), same[run]))
