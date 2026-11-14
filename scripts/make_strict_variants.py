# Make strict-universe copies of Steps 40a, 40b, 41a-41d and 42a: K, KWP and GU restricted to reps with strict_final 1
# (step34a_rep_origin_v2_final.tsv; the 1,359,273-rep catalog), outputs to step40s/, step41s/, step42s/. Originals
# untouched. Every replacement must occur exactly once in its source; nothing is written unless all checks pass.
import os
S = "/bigdata/stajichlab/lshad003/wf_protein_space/scripts/"
LOAD = ('STRICT = set()\n'
        'for _l in open(R + "step34a_rep_origin_v2_final.tsv"):\n'
        '    _f = _l.rstrip("\\n").split("\\t")\n'
        '    if _f[-1] == "1": STRICT.add(_f[0])\n')
HEAD = "# STRICT VARIANT (2026-11-12): K, KWP, GU limited to strict_final 1 reps (the 1,359,273-rep catalog); outputs in *s/ folders.\n"
P = {
 "step41a_gene_families.py": ("step41a_strict.py", [
   ('O = R + "step41/genes/"; T = R + "step41/tmp/"', 'O = R + "step41s/genes/"; T = R + "step41s/tmp/"'),
   ('CL = {r["rep"]: r["class4"] for r in tsv(R + "fourway_classes_n88.tsv") if r["class4"] in ("K", "KWP", "GU")}',
    LOAD + 'CL = {r["rep"]: r["class4"] for r in tsv(R + "fourway_classes_n88.tsv") if r["class4"] in ("K", "KWP", "GU") and r["rep"] in STRICT}')]),
 "step41b_neighbour_pairs.py": ("step41b_strict.py", [('O = R + "step41/"', 'O = R + "step41s/"')]),
 "step41c_matched_pairs.py": ("step41c_strict.py", [('results/step41/"', 'results/step41s/"')]),
 "step41d_q5_unique.py": ("step41d_strict.py", [('O = W + "/results/step41/"', 'O = W + "/results/step41s/"')]),
 "step40a_lineage_spread.py": ("step40a_strict.py", [
   ('O = R + "step40/"', 'O = R + "step40s/"'),
   ('for r in tsv(R + "fourway_classes_n88.tsv"):', LOAD + 'for r in tsv(R + "fourway_classes_n88.tsv"):'),
   ('if r["class4"] in ("K", "KWP", "GU"): CL[r["rep"]] = r["class4"]', 'if r["class4"] in ("K", "KWP", "GU") and r["rep"] in STRICT: CL[r["rep"]] = r["class4"]')]),
 "step40b_matched_spread.py": ("step40b_strict.py", [('results/step40/"', 'results/step40s/"')]),
 "step42a_neighbor_pfam.py": ("step42a_strict.py", [
   ('O = R + "step42/"', 'O = R + "step42s/"'),
   ('with gzip.open(R + "step37/gene_table.tsv.gz", "rt") as fh:', LOAD + 'with gzip.open(R + "step37/gene_table.tsv.gz", "rt") as fh:'),
   ('f[ix["class"]] if f[ix["class"]] in ("GU", "KWP", "K") else "other"', 'f[ix["class"]] if f[ix["class"]] in ("GU", "KWP", "K") and f[ix["rep95"]] in STRICT else "other"')])}
for src, (dst, E) in P.items():
    if os.path.exists(S + dst): raise SystemExit("REFUSING: %s exists, nothing written" % dst)
    t = open(S + src).read()
    for a, b in E:
        n = t.count(a)
        if n != 1: raise SystemExit("REFUSED: %d copies in %s of %s; nothing written" % (n, src, a[:70]))
OUT = {}
for src, (dst, E) in P.items():
    t = open(S + src).read()
    for a, b in E: t = t.replace(a, b)
    OUT[dst] = HEAD + t
for dst, t in OUT.items(): open(S + dst, "w").write(t)
print("wrote", ", ".join(sorted(OUT)))
