# Step 39f: element vs host. Per metagenome (88): Step 39d element class (as in Step 39e) and the deposit bins
# classified to a Microbacterium genus (GTDB genus starting g__Microbacterium; any quality). A missing bin does not mean
# the organism is absent (low-abundance genomes go unbinned), so only "bin present" is informative. Reports class x
# Microbacterium-bin presence by cohort and WF24 tank, and the GTDB species of the best Microbacterium bin by class.
import csv, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; D = W + "/results/step39/"; M = W + "/results/mag_deposit/"
P = {}
for l in open(D + "step39d_element_presence.txt"):
    f = l.rstrip("\n").split("\t")
    if len(f) >= 9 and f[0].startswith("UHM"): P[f[0]] = (f[1], float(f[5]), f[8])
def cls(p): return "A" if p >= 99 else "B-like" if p >= 40 else "partial" if p > 0 else "absent"
grp = {r["stem"]: "month" + r["month"] for r in csv.DictReader(open(W + "/metadata/wf22_design.tsv"), delimiter="\t")}
for r in csv.DictReader(open(W + "/metadata/wf23_wf24_sequenced_metadata.tsv"), delimiter="\t"):
    grp[r["stem"]] = "EM%s_tank%s" % (r["egg_mass"], r["tank"])
MB = collections.defaultdict(list)
for t in ("wf22_mag1470_table_named.tsv", "wf23_mag_table.tsv", "wf24_mag_table.tsv"):
    rd = csv.DictReader(open(M + t), delimiter="\t")
    for k in ("bin", "completeness", "contamination", "gtdb_classification"):
        if k not in rd.fieldnames: raise SystemExit("column %s missing in %s: %s" % (k, t, rd.fieldnames))
    for r in rd:
        x = r["gtdb_classification"].split(";"); g = x[-2] if len(x) > 1 else ""
        if g.startswith("g__Microbacterium"):
            MB[r["bin"].split("_R.bin.")[0]].append((float(r["completeness"]), float(r["contamination"]), x[-1], g, r["bin"]))
out = open(D + "step39f_host.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); out.write(t + "\n")
say("== stem, cohort, group, element class, pct, n Microbacterium bins, best bin (compl/contam), genus, species, element contig bins (39d)")
for s in sorted(P, key=lambda s: (P[s][0], grp.get(s, "-"), s)):
    b = sorted(MB[s], reverse=True)
    best = "%s(%.1f/%.1f)\t%s\t%s" % (b[0][4], b[0][0], b[0][1], b[0][3], b[0][2]) if b else "-\t-\t-"
    say(s, P[s][0], grp.get(s, "-"), cls(P[s][1]), P[s][1], len(b), best, P[s][2])
say("== cohort, group (WF22 pooled), element class, samples, with Microbacterium bin, with bin >= 50% complete")
c = collections.Counter(); cb = collections.Counter(); c50 = collections.Counter()
for s in P:
    k = (P[s][0], "all_months" if P[s][0] == "WF22" else grp.get(s, "-"), cls(P[s][1]))
    c[k] += 1; cb[k] += bool(MB[s]); c50[k] += any(x[0] >= 50 for x in MB[s])
for k in sorted(c): say(*k, c[k], cb[k], c50[k])
say("== element class, species of best Microbacterium bin, samples")
sp = collections.Counter((cls(P[s][1]), sorted(MB[s], reverse=True)[0][2]) for s in P if MB[s])
for k in sorted(sp): say(*k, sp[k])
out.close()
