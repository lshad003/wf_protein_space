# Patch for scripts/step46d_within_species.py: the per-MAG sign-test counts were numpy integers, so 2 ** n overflowed to 0
# once 64 or more MAGs were compared (ZeroDivisionError, job 32113155). Cast the counts to Python integers.
# Guarded: refuses unless the target text occurs exactly once.
P = "/bigdata/stajichlab/lshad003/wf_protein_space/scripts/step46d_within_species.py"
s = open(P).read()
old = "        n = gt + lt; p = min(1.0, 2 * sum("
new = "        gt, lt, eq = int(gt), int(lt), int(eq); n = gt + lt; p = min(1.0, 2 * sum("
if s.count(old) != 1: raise SystemExit("REFUSED: target found %d times" % s.count(old))
open(P, "w").write(s.replace(old, new)); print("patched")
