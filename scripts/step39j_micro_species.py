# Step 39j: element vs Microbacterium species clusters (Step 38a, 95% ANI, bins with GTDB genus g__Microbacterium*).
# Element status per sample from Step 39g (nucleotide): carrier = >= 80% of the 368 kb reference covered; fragment =
# aligned but < 80%; absent = not in 39g. Provisional variant from identity to the reference (A >= 0.999, B1 0.970 to
# < 0.974, B2 0.974 to < 0.980), to be replaced by Step 39i. Per Microbacterium cluster and group: carriers with a bin
# in the cluster / carriers, non-carriers with a bin in the cluster / non-carriers. Per-sample detail goes to file only.
import csv, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; D = W + "/results/step39/"
grp = {r["stem"]: "WF22" for r in csv.DictReader(open(W + "/metadata/wf22_design.tsv"), delimiter="\t")}
for r in csv.DictReader(open(W + "/metadata/wf23_wf24_sequenced_metadata.tsv"), delimiter="\t"):
    grp[r["stem"]] = r["wf_year"] if r["wf_year"] == "WF23" else "WF24_EM%s_tank%s" % (r["egg_mass"], r["tank"])
S88 = {l.split("\t")[0] for l in open(D + "step39d_element_presence.txt") if l.startswith("UHM")}
grp = {s: g for s, g in grp.items() if s in S88}
st = {s: ("absent", "-") for s in grp}
for l in open(D + "step39g_align.txt"):
    f = l.rstrip("\n").split("\t")
    if len(f) >= 10 and f[0] in st and f[7] != "NA":
        p, i = float(f[6]), float(f[7])
        v = "A" if i >= 0.999 else "B1" if 0.970 <= i < 0.974 else "B2" if 0.974 <= i < 0.980 else "other"
        st[f[0]] = ("carrier", v) if p >= 80 else ("fragment", v)
MC = collections.defaultdict(set); SP = collections.defaultdict(collections.Counter)
for r in csv.DictReader(open(W + "/results/step38/step38a_clusters.tsv"), delimiter="\t"):
    x = r["gtdb_classification"].split(";")
    if len(x) > 1 and x[-2].startswith("g__Microbacterium"):
        MC[r["species_cluster"]].add(r["stem"]); SP[r["species_cluster"]][x[-1]] += 1
out = open(D + "step39j_micro_species.txt", "w")
def say(*a, quiet=False):
    t = "\t".join(str(x) for x in a); out.write(t + "\n")
    if not quiet: print(t, flush=True)
say("Microbacterium species clusters", len(MC), "| status counts", dict(collections.Counter(v[0] for v in st.values())),
    "| carrier variants", dict(collections.Counter(v[1] for v in st.values() if v[0] == "carrier")))
G = sorted(set(grp.values()))
say("cluster", "bins_species_labels", "samples", *["%s carriers_with/carriers non_with/non" % g for g in G])
for c in sorted(MC, key=lambda c: -len(MC[c])):
    cells = []
    for g in G:
        car = [s for s in st if grp[s] == g and st[s][0] == "carrier"]; non = [s for s in st if grp[s] == g and st[s][0] == "absent"]
        cells.append("%d/%d %d/%d" % (sum(s in MC[c] for s in car), len(car), sum(s in MC[c] for s in non), len(non)))
    say(c, ";".join("%s:%d" % (k, n) for k, n in SP[c].most_common(2)), len(MC[c]), *cells)
say("== per sample: stem, group, status, variant, Microbacterium clusters", quiet=True)
for s in sorted(st, key=lambda s: (grp[s], s)):
    say(s, grp[s], st[s][0], st[s][1], ",".join(sorted(c for c in MC if s in MC[c])) or "-", quiet=True)
out.close()
