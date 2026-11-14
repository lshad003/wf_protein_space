# STRICT VARIANT (2026-11-12): K, KWP, GU limited to strict_final 1 reps (the 1,359,273-rep catalog); outputs in *s/ folders.
# Step 40a (v2): lineage spread of 95% clusters for all four classes. Members: clusters_95_n88.tsv (rep, member; grouped
# by rep, checked). EU = strict_final EU reps (step34a_rep_origin_v2_final.tsv, 41,114); K, KWP, GU = class4 from
# fourway_classes_n88.tsv (non-strict EU reps are left out). Member contig -> deposit bin (WF22 FASTA headers, WF23/WF24
# FCS ledgers) -> Step 38a species cluster (95% ANI) and the genus of the cluster's winner (full GTDB genus names; unassigned g__ not counted). Animal and cohort from the design tables.
# Per rep: members, binned members, froglets, cohorts, species and genera among binned members; species with >= 2
# members; genera supported by members from >= 2 froglets (one misbinned contig cannot make a rep multi-genus).
# Classes compared within froglet bins (1, 2-4, 5-9, 10-19, >= 20). Multi-species at 95% aa identity can be conservation;
# multi-genus is stricter but still not by itself transfer. Reps in >= 2 froglets -> results/step40/step40a_reps.tsv.gz.
import gzip, glob, os, csv, collections, re
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; M = R + "mag_deposit/"; O = R + "step40s/"
os.makedirs(O, exist_ok=True)
CLASSES = ("K", "KWP", "GU", "EU")
def tsv(p): return csv.DictReader(open(p), delimiter="\t")
EU = {r["rep"] for r in tsv(R + "step34a_rep_origin_v2_final.tsv") if r["class4"] == "EU" and r["strict_final"] == "1"}
if len(EU) != 41114: raise SystemExit("ABORT: strict_final EU reps %d" % len(EU))
CL = {}
STRICT = set()
for _l in open(R + "step34a_rep_origin_v2_final.tsv"):
    _f = _l.rstrip("\n").split("\t")
    if _f[-1] == "1": STRICT.add(_f[0])
for r in tsv(R + "fourway_classes_n88.tsv"):
    if r["class4"] in ("K", "KWP", "GU") and r["rep"] in STRICT: CL[r["rep"]] = r["class4"]
for r in EU: CL[r] = "EU"
AN, CO = {}, {}
for r in tsv(W + "/metadata/wf22_design.tsv"): AN[r["stem"]] = r["animal"]; CO[r["stem"]] = "WF22"
for r in tsv(W + "/metadata/wf23_wf24_sequenced_metadata.tsv"): AN[r["stem"]] = r["animal"]; CO[r["stem"]] = r["wf_year"]
SPC, GW = {}, {}
for r in tsv(R + "step38/step38a_clusters.tsv"):
    SPC[r["bin"]] = r["species_cluster"]
    if r["winner"] == "1":
        x = r["gtdb_classification"].split(";"); GW[r["species_cluster"]] = x[-2] if len(x) > 1 else "g__"
GEN = {b: GW.get(c, "g__") for b, c in SPC.items()}
print("species clusters", len(GW), "| without a genus label", sum(1 for g in GW.values() if g == "g__"), "| genera", len(set(GW.values()) - {"g__"}), flush=True)
BIN = {}
for f in glob.glob(M + "wf22_deposit_fasta/*.fsa.gz"):
    b = os.path.basename(f)[:-len(".fsa.gz")]; s = b.split("_R.bin.")[0]
    with gzip.open(f, "rt") as fh:
        for l in fh:
            if l[0] == ">": BIN[(s, l[1:].split()[0])] = b
for coh in ("wf23", "wf24"):
    for r in tsv(M + "wf2324_fcs/final_ledger_%s.tsv" % coh): BIN[(r["bin"].split("_R.bin.")[0], r["contig"])] = r["bin"]
print("reps by class", dict(collections.Counter(CL.values())), "| contig->bin", len(BIN), "| bins in 38a", len(SPC), flush=True)
def fb(n): return "1" if n == 1 else "2-4" if n < 5 else "5-9" if n < 10 else "10-19" if n < 20 else ">=20"
S = collections.defaultdict(collections.Counter); MED = collections.defaultdict(list); done = set(); nost = collections.Counter()
og = gzip.open(O + "step40a_reps.tsv.gz", "wt")
og.write("rep\tclass\tmembers\tbinned\tfroglets\tcohorts\tspecies\tspecies_ge2\tgenera\tgenera_ge2f\tspecies_list\n")
def flush(rep, mem):
    if rep in done: og.close(); raise SystemExit("ABORT: rep %s not contiguous in clusters_95_n88.tsv" % rep)
    done.add(rep); c = CL.get(rep)
    if c is None: return
    fr, co, sp, ge, nb = set(), set(), collections.Counter(), collections.defaultdict(set), 0
    for m in mem:
        s, rest = m.split("__", 1); ct = rest.rsplit("_", 1)[0]
        if s in AN: fr.add(AN[s]); co.add(CO[s])
        else: nost[s] += 1
        b = BIN.get((s, ct))
        if b and b in SPC:
            nb += 1; sp[SPC[b]] += 1
            if GEN[b] != "g__": ge[GEN[b]].add(AN.get(s, s))
    n2 = sum(1 for v in sp.values() if v >= 2); g2 = sum(1 for v in ge.values() if len(v) >= 2); k = (c, fb(len(fr)))
    S[k]["reps"] += 1; S[k]["binned"] += nb > 0
    if nb:
        S[k]["sp1"] += len(sp) == 1; S[k]["sp2"] += len(sp) >= 2; S[k]["sp2s"] += n2 >= 2
        S[k]["gen2"] += len(ge) >= 2; S[k]["gen2f"] += g2 >= 2; MED[k].append(nb / len(mem))
    if len(fr) >= 2:
        og.write("%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s\n" % (rep, c, len(mem), nb, len(fr), len(co), len(sp), n2, len(ge), g2, ",".join(sorted(sp))))
cur, mem = None, []
with open(R + "clusters_95_n88.tsv") as fh:
    for l in fh:
        r, m = l.rstrip("\n").split("\t")
        if r != cur:
            if cur is not None: flush(cur, mem)
            cur, mem = r, []
        mem.append(m)
if cur is not None: flush(cur, mem)
og.close()
out = open(O + "step40a_summary.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); out.write(t + "\n")
say("reps seen", len(done), "| member stems without design row", len(nost), dict(nost.most_common(3)))
say("class", "froglets", "reps", "pct_any_binned", "of_binned: pct_1_species", "pct_ge2_species", "pct_ge2_species_ge2_members",
    "pct_ge2_genera", "pct_ge2_genera_ge2_froglets", "median_binned_member_frac")
for c in CLASSES:
    for b in ("1", "2-4", "5-9", "10-19", ">=20"):
        x = S[(c, b)]; n = x["binned"]; v = sorted(MED[(c, b)])
        p = lambda k: "%.2f" % (100.0 * x[k] / n) if n else "NA"
        say(c, b, x["reps"], "%.2f" % (100.0 * n / x["reps"]) if x["reps"] else "NA", p("sp1"), p("sp2"), p("sp2s"), p("gen2"), p("gen2f"),
            "%.3f" % v[len(v) // 2] if v else "NA")
out.close()
