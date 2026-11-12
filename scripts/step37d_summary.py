# Step 37d summary: geNomad classes of EU-dense contigs vs length-matched single-EU contigs, CheckV if present.
import os, csv, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; D = W + "/results/step37d/"
P = D + "genomad/step37d_contigs_"
LOG = open(D + "step37d_summary.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); LOG.write(t + "\n")
def rd(p):
    with open(p) as fh: return list(csv.DictReader(fh, delimiter="\t"))
sel = rd(D + "selected_contigs.tsv")
nm = lambda r: "%s__%s__%s" % (r["set"], r["stem"], r["contig"])
agg = {r["seq_name"]: r for r in rd(P + "aggregated_classification/step37d_contigs_aggregated_classification.tsv")}
pla = {r["seq_name"]: r for r in rd(P + "summary/step37d_contigs_plasmid_summary.tsv")}
vir = collections.defaultdict(list)
for r in rd(P + "summary/step37d_contigs_virus_summary.tsv"): vir[r["seq_name"].split("|")[0]].append(r)
cv = {}
if os.path.exists(D + "checkv/quality_summary.tsv"):
    for r in rd(D + "checkv/quality_summary.tsv"): cv[r["contig_id"]] = r
say("selected", len(sel), "with aggregated scores", sum(nm(r) in agg for r in sel), "plasmid calls", len(pla),
    "contigs with a virus call", len(vir), "CheckV rows", len(cv))
def top(n):
    a = agg.get(n)
    if not a: return "none"
    return max(("chromosome", "plasmid", "virus"), key=lambda k: float(a[k + "_score"]))
def ebin(r):
    k = int(r["n_EU"]); return "1" if k == 1 else ("10-19" if k < 20 else ("20-49" if k < 50 else ">=50"))
grp = collections.defaultdict(collections.Counter)
out = []
for r in sel:
    n = nm(r); v = vir.get(n, []); whole = [x for x in v if "|provirus" not in x["seq_name"]]
    pv = [x for x in v if "|provirus" in x["seq_name"]]; p = pla.get(n); t = top(n)
    q = ";".join(cv[x["seq_name"]]["checkv_quality"] for x in v if x["seq_name"] in cv) or "-"
    for g in (r["set"], r["set"] + " n_EU " + ebin(r)):
        c = grp[g]; c["contigs"] += 1; c["top_" + t] += 1
        c["virus_whole"] += bool(whole); c["provirus"] += bool(pv); c["plasmid"] += bool(p)
    a = agg.get(n, {})
    out.append((r["set"], r["stem"], r["contig"], r["n_EU"], r["contig_length"], t,
                a.get("chromosome_score", "-"), a.get("plasmid_score", "-"), a.get("virus_score", "-"),
                len(whole), len(pv), ";".join(x["topology"] for x in v) or "-",
                ";".join(x["taxonomy"].split(";")[-1] or x["taxonomy"] for x in v) or "-", q,
                p["topology"] if p else "-", p["conjugation_genes"] if p else "-"))
H = ("set", "stem", "contig", "n_EU", "contig_length", "top_class", "chromosome_score", "plasmid_score", "virus_score",
     "virus_whole", "n_provirus", "virus_topology", "virus_taxon", "checkv_quality", "plasmid_topology", "conjugation_genes")
with open(D + "genomad_by_contig.tsv", "w") as o:
    o.write("\t".join(H) + "\n")
    for x in out: o.write("\t".join(map(str, x)) + "\n")
say("== group, contigs, top class chromosome / plasmid / virus / none, whole-contig virus, >= 1 provirus, plasmid call")
for g in sorted(grp):
    c = grp[g]; n = c["contigs"]
    say(g, n, *["%s %d (%.1f%%)" % (k, c[k], 100.0 * c[k] / n) for k in
               ("top_chromosome", "top_plasmid", "top_virus", "top_none", "virus_whole", "provirus", "plasmid")])
say("== 30 densest contigs: " + ", ".join(H))
for x in sorted((x for x in out if x[0] == "dense"), key=lambda x: (-int(x[3]), x[1], x[2]))[:30]: say(*x)
LOG.close()
