# Step 37d prep: contigs with >= 10 EU genes and length-matched contigs with exactly 1 EU gene,
# extracted from the assemblies for geNomad. Inputs: results/step37/contig_eu_summary.tsv, assemblies.
import os, gzip, bisect, collections, statistics
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step37d/"
FEC = "/bigdata/stajichlab/shared/projects/Herptile/Metagenome/Fecal"
FA = D + "step37d_contigs.fna"
if os.path.exists(FA): raise SystemExit("REFUSING: " + FA + " exists")
os.makedirs(D, exist_ok=True)
rows = []
with open(R + "step37/contig_eu_summary.tsv") as fh:
    h = next(fh).rstrip("\n").split("\t")
    for l in fh:
        r = dict(zip(h, l.rstrip("\n").split("\t")))
        rows.append((r["stem"], r["contig"], int(r["n_EU"]), int(r["last_gene_end"])))
dense = [x for x in rows if x[2] >= 10]; single = sorted((x for x in rows if x[2] == 1), key=lambda x: x[3])
print("dense (>= 10 EU)", len(dense), "single-EU pool", len(single), flush=True)
if len(dense) != 3624 or len(single) != 99626: raise SystemExit("ABORT: contig counts")
keys = [x[3] for x in single]; used = [False] * len(single); pairs = []
for d in sorted(dense, key=lambda x: (-x[3], x[0], x[1])):
    i = bisect.bisect_left(keys, d[3]); lo, hi = i - 1, i
    while lo >= 0 and used[lo]: lo -= 1
    while hi < len(keys) and used[hi]: hi += 1
    j = lo if hi >= len(keys) or (lo >= 0 and d[3] - keys[lo] <= keys[hi] - d[3]) else hi
    used[j] = True; pairs.append((d, single[j]))
rat = [c[3] / d[3] for d, c in pairs]
print("control / dense length (last gene end): median %.3f, >= 0.8 in %d of %d pairs; median dense %d, control %d"
      % (statistics.median(rat), sum(r >= 0.8 for r in rat), len(rat),
         statistics.median(d[3] for d, _ in pairs), statistics.median(c[3] for _, c in pairs)), flush=True)
need = {}
for k, (d, c) in enumerate(pairs):
    need[(d[0], d[1])] = ("dense", k, d); need[(c[0], c[1])] = ("ctrl", k, c)
by = collections.defaultdict(set)
for s, c in need: by[s].add(c)
L = {}
with open(FA, "w") as o:
    for s in sorted(by):
        keep = False
        with gzip.open("%s/results/%s/scaffolds/%s_R.fa.gz" % (FEC, s, s), "rt") as fh:
            for l in fh:
                if l[0] == ">":
                    c = l[1:].split()[0]; keep = c in by[s]
                    if keep: o.write(">%s__%s__%s\n" % (need[(s, c)][0], s, c)); L[(s, c)] = 0
                elif keep:
                    o.write(l); L[(s, c)] += len(l.strip())
miss = set(need) - set(L)
if miss: raise SystemExit("ABORT: %d contigs not found, e.g. %s" % (len(miss), sorted(miss)[:3]))
with open(D + "selected_contigs.tsv", "w") as o:
    o.write("set\tpair\tstem\tcontig\tn_EU\tlast_gene_end\tcontig_length\n")
    for (s, c), (lab, k, x) in sorted(need.items(), key=lambda z: (z[1][1], z[1][0])):
        o.write("%s\t%d\t%s\t%s\t%d\t%d\t%d\n" % (lab, k, s, c, x[2], x[3], L[(s, c)]))
print("contigs written", len(L), "bp", sum(L.values()), flush=True)
