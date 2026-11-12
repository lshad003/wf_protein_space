# Guarded in-place edit of step40a_lineage_spread.py: use full GTDB genus names of the species-cluster winner (GTDB
# treats _A/_B suffixes as separate genera). The suffix-merged run is kept as *_genus_merged.txt in results/step40/.
import sys
P = "/bigdata/stajichlab/lshad003/wf_protein_space/scripts/step40a_lineage_spread.py"
E = [('re.sub(r"_[A-Z]+$", "", x[-2]) if len(x) > 1 else "g__"', 'x[-2] if len(x) > 1 else "g__"'),
     ("(GTDB _A/_B suffix stripped; unassigned g__ not counted)", "(full GTDB genus names; unassigned g__ not counted)")]
t = open(P).read()
for old, new in E:
    if t.count(old) != 1: sys.exit("REFUSED: target found %d times: %s" % (t.count(old), old[:70]))
    t = t.replace(old, new)
open(P, "w").write(t); print("patched", P)
