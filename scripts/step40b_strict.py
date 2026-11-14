# STRICT VARIANT (2026-11-12): K, KWP, GU limited to strict_final 1 reps (the 1,359,273-rep catalog); outputs in *s/ folders.
# Step 40b (v2): opportunity-matched lineage spread for K, KWP, GU, EU from results/step40/step40a_reps.tsv.gz (reps in
# >= 2 froglets). Breadth counts only reps with >= 2 binned members. Strata = froglet bin (2-4, 5-9, 10-19, >= 20) x
# binned-member bin (2, 3-4, 5-9, >= 10). Per stratum and class: reps, % one species, % >= 2 species each with >= 2
# members, % >= 2 genera, % >= 2 genera each supported by >= 2 froglets. Pooled: every class directly standardized to
# EU's stratum mix (strata missing any class dropped; EU share kept reported). Multi-genus is not by itself transfer.
import gzip, csv, collections
O = "/bigdata/stajichlab/lshad003/wf_protein_space/results/step40s/"
CLASSES = ("K", "KWP", "GU", "EU"); MET = ("sp1", "sp2s", "gen2", "gen2f")
FB = ["2-4", "5-9", "10-19", ">=20"]; BB = ["2", "3-4", "5-9", ">=10"]
def fb(n): return "2-4" if n < 5 else "5-9" if n < 10 else "10-19" if n < 20 else ">=20"
def bb(n): return "2" if n == 2 else "3-4" if n < 5 else "5-9" if n < 10 else ">=10"
N = collections.defaultdict(collections.Counter); excl = collections.Counter()
with gzip.open(O + "step40a_reps.tsv.gz", "rt") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        b = int(r["binned"]); c = r["class"]
        if b < 2: excl[c] += 1; continue
        x = N[(c, fb(int(r["froglets"])), bb(b))]
        x["n"] += 1; x["sp1"] += r["species"] == "1"; x["sp2s"] += int(r["species_ge2"]) >= 2
        x["gen2"] += int(r["genera"]) >= 2; x["gen2f"] += int(r["genera_ge2f"]) >= 2
out = open(O + "step40b_matched_spread.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); out.write(t + "\n")
say("reps in >= 2 froglets with < 2 binned members (excluded):", dict(excl))
say("class", "froglets", "binned", "reps", "pct_1_species", "pct_ge2_species_ge2_members", "pct_ge2_genera", "pct_ge2_genera_ge2_froglets")
ST = [(f, b) for f in FB for b in BB]
for c in CLASSES:
    for s in ST:
        x = N[(c,) + s]
        if x["n"]: say(c, s[0], s[1], x["n"], *["%.2f" % (100.0 * x[m] / x["n"]) for m in MET])
keep = [s for s in ST if all(N[(c,) + s]["n"] for c in CLASSES)]
EN = sum(N[("EU",) + s]["n"] for s in keep); ET = sum(N[("EU",) + s]["n"] for s in ST)
say("== pooled, each class standardized to EU stratum mix; EU reps kept %d of %d" % (EN, ET))
say("class", *MET)
for c in CLASSES:
    say(c, *["%.2f" % (100.0 * sum(N[("EU",) + s]["n"] / EN * N[(c,) + s][m] / N[(c,) + s]["n"] for s in keep)) if EN else "NA" for m in MET])
out.close()
