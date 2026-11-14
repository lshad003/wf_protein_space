# Patch step41b_strict.py: family class = most common strict class (K, KWP, GU, EU) among member genes; other only if none.
P = "/bigdata/stajichlab/lshad003/wf_protein_space/scripts/step41b_strict.py"; t = open(P).read()
E = [('FC = [max(range(5), key=lambda j: v[j]) for v in FCL]', 'FC = [max(range(4), key=lambda j: v[j]) if any(v[:4]) else 4 for v in FCL]'),
     ('# STRICT VARIANT (2026-11-12):', '# Family class in this variant: most common strict class among member genes; other only if none.\n# STRICT VARIANT (2026-11-12):')]
for a, b in E:
    n = t.count(a)
    if n != 1: raise SystemExit("REFUSED: %d copies of %s; nothing written" % (n, a))
for a, b in E: t = t.replace(a, b)
open(P, "w").write(t); print("patched", P)
