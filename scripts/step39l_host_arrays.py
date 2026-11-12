# Step 39l: CRISPR arrays (minced 0.4.2) in the UHM102.35766 assembly, which carries the A copy of the element; minced
# found no array on any element contig (step39k_minced.txt). Per array: contig, range, repeats, repeat length, first
# repeat, deposit bin and GTDB genus of that contig; then arrays grouped by identical repeat. Question: does the
# element's host bin (UHM102.35766_R.bin.46, Microbacterium) carry arrays that the element's type I-E Cas genes could use
# in trans? This only lists candidate arrays; it does not test repeat type or activity.
import gzip, glob, os, csv, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; D = W + "/results/step39/"; M = W + "/results/mag_deposit/"
S0, B0 = "UHM102.35766", "UHM102.35766_R.bin.46"
BIN = {}
for f in glob.glob(M + "wf22_deposit_fasta/%s_R.bin.*.fsa.gz" % S0):
    b = os.path.basename(f)[:-len(".fsa.gz")]
    with gzip.open(f, "rt") as fh:
        for l in fh:
            if l[0] == ">": BIN[l[1:].split()[0]] = b
GT = {}
for r in csv.DictReader(open(M + "wf22_mag1470_table_named.tsv"), delimiter="\t"):
    x = r["gtdb_classification"].split(";"); GT[r["bin"]] = x[-2] if len(x) > 1 else "-"
arrays, seq, cur = [], None, None
for l in open(D + "step39k_minced_%s_all.txt" % S0):
    if l.startswith("Sequence '"): seq = l.split("'")[1]; cur = None
    elif l.startswith("CRISPR"):
        p = l.split(); cur = {"contig": seq, "range": "%s-%s" % (p[3], p[5]), "rep": None, "n": 0}; arrays.append(cur)
    elif cur is not None and l[:1].isdigit():
        f = l.split(); cur["n"] += 1
        if cur["rep"] is None: cur["rep"] = f[1]
out = open(D + "step39l_host_arrays.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); out.write(t + "\n")
say("arrays", len(arrays), "| on binned contigs", sum(a["contig"] in BIN for a in arrays), "| on %s" % B0, sum(BIN.get(a["contig"]) == B0 for a in arrays))
say("contig", "range", "repeats", "repeat_len", "first_repeat", "bin", "genus")
for a in sorted(arrays, key=lambda a: (BIN.get(a["contig"], "~"), -a["n"])):
    b = BIN.get(a["contig"], "unbinned"); say(a["contig"], a["range"], a["n"], len(a["rep"] or ""), a["rep"], b, GT.get(b, "-"))
say("== identical first repeats: repeat, arrays, bins")
g = collections.defaultdict(list)
for a in arrays: g[a["rep"]].append(BIN.get(a["contig"], "unbinned"))
for r, bs in sorted(g.items(), key=lambda t: -len(t[1])): say(r, len(bs), ",".join(sorted(set(bs))))
out.close()
