# Step 38a summary: species-level clusters (dRep secondary clusters, 95% ANI) of the pooled deposit MAGs.
import csv, collections
D = "/bigdata/stajichlab/lshad003/wf_protein_space/results/step38/"
def rd(p, delim):
    with open(p) as fh: return list(csv.DictReader(fh, delimiter=delim))
G = {r["genome"]: r for r in rd(D + "genome_cohort.tsv", "\t")}
C = rd(D + "drep/data_tables/Cdb.csv", ","); WIN = {r["genome"] for r in rd(D + "drep/data_tables/Wdb.csv", ",")}
out = open(D + "step38a_summary.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); out.write(t + "\n")
cl = collections.defaultdict(list)
for r in C: cl[r["secondary_cluster"]].append(G[r["genome"]])
say("input genomes", len(G), "passing dRep filters", len(C), "species clusters (95% ANI)", len(cl), "winners", len(WIN))
say("clusters by number of genomes: 1", sum(len(v) == 1 for v in cl.values()), "2-4", sum(2 <= len(v) <= 4 for v in cl.values()),
    "5-9", sum(5 <= len(v) <= 9 for v in cl.values()), ">=10", sum(len(v) >= 10 for v in cl.values()))
nc = collections.Counter(len({g["cohort"] for g in v}) for v in cl.values())
say("clusters by cohorts spanned: 1", nc[1], "2", nc[2], "3", nc[3])
with open(D + "step38a_clusters.tsv", "w") as o:
    o.write("genome\tbin\tcohort\tstem\tanimal\tspecies_cluster\twinner\tgtdb_classification\n")
    for r in C:
        g = G[r["genome"]]
        o.write("\t".join([r["genome"], g["bin"], g["cohort"], g["stem"], g["animal"], r["secondary_cluster"],
                           str(int(r["genome"] in WIN)), g["gtdb_classification"]]) + "\n")
say("== 20 largest clusters: cluster, genomes, froglets, cohorts, GTDB genus and species of the winner")
for k, v in sorted(cl.items(), key=lambda kv: (-len(kv[1]), kv[0]))[:20]:
    w = [g for g in v if g["genome"] in WIN] or v; t = w[0]["gtdb_classification"].split(";")
    say(k, len(v), len({g["animal"] for g in v}), ",".join(sorted({g["cohort"] for g in v})), t[-2] if len(t) > 1 else "-", t[-1])
out.close()
