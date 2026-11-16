# Step 46g summary: which MAGs hold the undetected pairs of Step 46g (results/step46/step46g_per_mag.tsv; lambda 10,
# standard rule; K = half-B test set). For each count column: total, MAGs with >= 1, and how many MAGs (largest first)
# hold half and 80% of it. Then the 15 MAGs with the most EU undetected pairs. Descriptive.
# Output results/step46/step46g_top_mags.txt (written as .part, renamed on success).
import os, csv, re
W = "/bigdata/stajichlab/lshad003/wf_protein_space/results/step46/"; OUT = W + "step46g_top_mags.txt"
if os.path.exists(OUT): raise SystemExit("REFUSING: " + OUT + " exists")
R = list(csv.DictReader(open(W + "step46g_per_mag.tsv"), delimiter="\t")); cols = list(R[0].keys()); meta = cols[:cols.index("cells_all")]
out = open(OUT + ".part", "w")
def say(*a):
    t = "\t".join(str(v) for v in a); print(t, flush=True); out.write(t + "\n")
def hold(col, f):
    v = sorted((int(r[col]) for r in R), reverse=True); tot = sum(v); c = 0
    for i, x in enumerate(v, 1):
        c += x
        if tot and c >= f * tot: return i
    return 0
say("MAGs", len(R), "| reps.tsv columns:", ", ".join(meta))
say("column", "total", "MAGs with >= 1", "MAGs holding half", "MAGs holding 80%")
for c in ("cells_all", "cells_lt1", "cells_1to20", "cells_ge20", "EU_all_pairs", "EU_all_undetected", "EU_lt1_undetected", "EU_1to20_pairs",
          "EU_1to20_undetected", "EU_ge20_undetected", "GU_all_undetected", "KhalfB_all_pairs", "KhalfB_all_undetected", "KhalfB_1to20_undetected"):
    say(c, sum(int(r[c]) for r in R), sum(1 for r in R if int(r[c]) > 0), hold(c, 0.5), hold(c, 0.8))
top = sorted(R, key=lambda r: -int(r["EU_all_undetected"])); n = hold("EU_all_undetected", 0.5); sm = lambda c, rr: sum(int(r[c]) for r in rr)
say("the %d MAGs holding half of EU undetected pairs hold" % n, "%.1f%% of EU pairs" % (100 * sm("EU_all_pairs", top[:n]) / max(sm("EU_all_pairs", R), 1)),
    "%.1f%% of binned cells" % (100 * sm("cells_all", top[:n]) / max(sm("cells_all", R), 1)),
    "%.1f%% of cells with 1 to 20%% of markers missed" % (100 * sm("cells_1to20", top[:n]) / max(sm("cells_1to20", R), 1)),
    "%.1f%% of K (half B) undetected pairs" % (100 * sm("KhalfB_all_undetected", top[:n]) / max(sm("KhalfB_all_undetected", R), 1)))
tx = [c for c in meta if re.search("bin|stem|class|gtdb|tax|genus|family|species|member", c, re.I)] or meta[:5]
num = ("cells_all", "cells_lt1", "cells_1to20", "cells_ge20", "EU_all_pairs", "EU_all_undetected", "EU_lt1_undetected", "EU_1to20_pairs",
       "EU_1to20_undetected", "KhalfB_all_pairs", "KhalfB_all_undetected", "KhalfB_1to20_pairs", "KhalfB_1to20_undetected")
say(*tx, *num)
for r in top[:15]: say(*[r[c][-70:] for c in tx], *[r[c] for c in num])
out.close(); os.replace(OUT + ".part", OUT)
