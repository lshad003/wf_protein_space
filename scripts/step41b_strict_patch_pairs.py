# Patch step41b_strict.py: count an adjacent pair only when both genes belong to strict reps (class != other at the
# gene level); every gene stays in the contig order, so no pair is formed across an excluded gene. Refuses if 41b has
# already started in the strict41 job, or unless each target occurs exactly once.
import glob
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; P = W + "/scripts/step41b_strict.py"
if any("== step41b_strict" in open(f).read() for f in glob.glob(W + "/logs/strict41.*.log")):
    raise SystemExit("REFUSING: step41b_strict has already started in strict41; patching now would not affect it")
t = open(P).read()
E = [('gm[g] = i', 'gm[g] = (i, c != "other")'),
     ('lst.append((int(n), f[3] == "1", i))', 'lst.append((int(n), f[3] == "1", i[0], i[1]))'),
     ('for (n1, s1, a), (n2, s2, b) in zip(lst, lst[1:]):', 'for (n1, s1, a, k1), (n2, s2, b, k2) in zip(lst, lst[1:]):\n        if not (k1 and k2): continue'),
     ('# Family class in this variant:', '# Pairs in this variant: counted only when both adjacent genes belong to strict reps (gene order keeps every gene).\n# Family class in this variant:')]
for a, b in E:
    n = t.count(a)
    if n != 1: raise SystemExit("REFUSED: %d copies of %s; nothing written" % (n, a))
for a, b in E: t = t.replace(a, b)
open(P, "w").write(t); print("patched", P)
