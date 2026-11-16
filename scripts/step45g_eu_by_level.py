# Step 45g: (a) where the EU and GU genes of the 416 representative MAGs sit, by GTDB assignment level (pooled
# strict-gene counts, share of all MAG-borne EU and GU genes, pooled EU+GU share); (b) every MAG in a family that
# contains a family-assigned, genus-unresolved MAG, for a descriptive within-family comparison.
# Input results/step45/step45e_joined.tsv. Output results/step45/step45g_eu_by_level.txt.
import csv, os
D = "/bigdata/stajichlab/lshad003/wf_protein_space/results/step45/"; OUT = D + "step45g_eu_by_level.txt"
if os.path.exists(OUT): raise SystemExit("REFUSING: " + OUT + " exists")
NAMES = ("species assigned", "genus assigned, species unresolved", "family assigned, genus unresolved", "family unresolved")
J = list(csv.DictReader(open(D + "step45e_joined.tsv"), delimiter="\t"))
for x in J:
    x["rank"] = int(x["rank"])
    for k in ("st", "eu", "gu"): x[k] = int(x[k])
out = open(OUT, "w")
def say(*a):
    t = "\t".join(str(v) for v in a); print(t, flush=True); out.write(t + "\n")
TS = sum(x["st"] for x in J); TE = sum(x["eu"] for x in J); TG = sum(x["gu"] for x in J)
say("(a) assignment", "MAGs", "strict genes", "EU genes", "% of MAG-borne EU", "pooled EU %", "GU genes", "% of MAG-borne GU", "pooled GU %", "pooled EU+GU %")
for k in range(4):
    S = [x for x in J if x["rank"] == k]
    if not S: continue
    st = sum(x["st"] for x in S); eu = sum(x["eu"] for x in S); gu = sum(x["gu"] for x in S)
    say(NAMES[k], len(S), st, eu, "%.1f" % (100 * eu / TE), "%.2f" % (100 * eu / st), gu, "%.1f" % (100 * gu / TG),
        "%.2f" % (100 * gu / st), "%.2f" % (100 * (eu + gu) / st))
say("total", len(J), TS, TE, "100.0", "%.2f" % (100 * TE / TS), TG, "100.0", "%.2f" % (100 * TG / TS), "%.2f" % (100 * (TE + TG) / TS))
U = sorted({x["fam"] for x in J if x["rank"] == 2})
say("(b) family", "assignment", "bin", "EU % of strict genes", "GU % of strict genes", "classification")
for f in U:
    for x in sorted((x for x in J if x["fam"] == f), key=lambda x: (x["rank"], x["bin"])):
        say(f, NAMES[x["rank"]], x["bin"], "%.2f" % (100 * x["eu"] / x["st"]), "%.2f" % (100 * x["gu"] / x["st"]), x["tax"])
out.close()
