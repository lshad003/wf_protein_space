# Step 37h: Step 37g viral share on the strict universe (K, KWP, GU limited to strict_final 1 reps, as in the
# 1,359,273-rep catalog; EU = strict_final EU). Input results/step37g/rep95_context.tsv.gz (95% clusters with genes on
# EU-carrying contigs). A cluster is viral if any of its genes lies in a geNomad virus region. Checks: EU_strict and
# K_all must reproduce Step 37g (41,104 / 3,537 and 690,553 / 17,869). Length bins use the rep's protein length
# (catalog/db/LsPS_AA_95_rep.fasta): < 99 aa, 99-198, >= 199 (matching 37g's < 300, 300-599, >= 600 nt).
import gzip, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step37g/"
STRICT = set()
for l in open(R + "step34a_rep_origin_v2_final.tsv"):
    f = l.rstrip("\n").split("\t")
    if f[-1] == "1": STRICT.add(f[0])
ROWS = []
with gzip.open(D + "rep95_context.tsv.gz", "rt") as fh:
    ix = {k: i for i, k in enumerate(next(fh).rstrip("\n").split("\t"))}
    for l in fh:
        f = l.rstrip("\n").split("\t")
        ROWS.append((f[ix["rep95"]], f[ix["class"]], f[ix["strict_final_EU"]] in ("1", "True"), int(f[ix["genes"]]),
                     int(f[ix["genes_in_virus"]]), int(f[ix["complete_genes"]]), int(f[ix["complete_in_virus"]])))
NEED = {r[0] for r in ROWS}; LEN = {}; cur = None
for l in open(W + "/catalog/db/LsPS_AA_95_rep.fasta"):
    if l[0] == ">":
        cur = l[1:].split()[0]
        if cur in NEED: LEN[cur] = 0
        else: cur = None
    elif cur: LEN[cur] += len(l.strip().rstrip("*"))
def VIR(n, v): return n > 0 and v / n >= 0.5  # Step 37g rule: at least half of the genes in virus regions
C = collections.defaultdict(lambda: [0] * 6); B = collections.defaultdict(lambda: [[0, 0], [0, 0], [0, 0]])
for rep, k, eu, g, gv, cg, cv in ROWS:
    keys = ["K_all"] if k == "K" else []
    if eu: keys.append("EU_strict")
    elif k in ("K", "KWP", "GU") and rep in STRICT: keys.append(k + "_strict")
    for key in keys:
        x = C[key]; x[0] += 1; x[1] += VIR(g, gv); x[2] += g; x[3] += gv
        if cg: x[4] += 1; x[5] += VIR(cg, cv)
        n = LEN.get(rep, 0); b = 0 if n < 99 else 1 if n < 199 else 2; B[key][b][0] += 1; B[key][b][1] += VIR(g, gv)
out = open(D + "step37h_strict_summary_v2.txt", "w")
def say(*a):
    t = "\t".join(str(v) for v in a); print(t, flush=True); out.write(t + "\n")
def pc(a, b): return "%.2f" % (100.0 * a / b) if b else "NA"
say("set", "clusters", "viral", "%", "genes", "genes in virus", "%", "clusters with a complete gene", "viral", "%", "<99 aa: n viral%", "99-198 aa", ">=199 aa")
for k in ("EU_strict", "GU_strict", "KWP_strict", "K_strict", "K_all"):
    x = C[k]; say(k, x[0], x[1], pc(x[1], x[0]), x[2], x[3], pc(x[3], x[2]), x[4], x[5], pc(x[5], x[4]),
                  *["%d %s" % (B[k][i][0], pc(B[k][i][1], B[k][i][0])) for i in range(3)])
say("checks vs Step 37g: EU_strict 41104 / 3537; K_all 690553 / 17869; reps without a length:", len(NEED) - len(LEN))
out.close()
