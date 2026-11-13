# Patch 37h: use the Step 37g rule (cluster viral if >= half of its genes lie in virus regions; complete-gene version
# likewise) instead of "any gene". Output renamed _v2. Refuses unless each target occurs exactly once.
P = "/bigdata/stajichlab/lshad003/wf_protein_space/scripts/step37h_strict_summary.py"; t = open(P).read()
E = [('C = collections.defaultdict(lambda: [0] * 6)', 'def VIR(n, v): return n > 0 and v / n >= 0.5  # Step 37g rule: at least half of the genes in virus regions\nC = collections.defaultdict(lambda: [0] * 6)'),
     ('x[1] += gv > 0;', 'x[1] += VIR(g, gv);'), ('x[5] += cv > 0', 'x[5] += VIR(cg, cv)'), ('B[key][b][1] += gv > 0', 'B[key][b][1] += VIR(g, gv)'),
     ('"step37h_strict_summary.txt"', '"step37h_strict_summary_v2.txt"')]
for a, b in E:
    n = t.count(a)
    if n != 1: raise SystemExit("REFUSED: %d copies of %s; nothing written" % (n, a))
for a, b in E: t = t.replace(a, b)
open(P, "w").write(t); print("patched", P)
