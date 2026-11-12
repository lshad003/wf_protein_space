# Guarded in-place edit of step40a_lineage_spread.py (v2). Fix: genus was taken from each bin's own GTDB label, so one
# 95% ANI species cluster could count as two genera (bins labelled g__X vs unassigned g__, or g__X vs g__X_B). Now each
# bin takes the genus of its species cluster's winner, GTDB suffixes (_A, _B ...) are stripped, and unassigned g__ is not
# counted as a genus. Refuses unless every target occurs exactly once; writes nothing on refusal.
import sys
P = "/bigdata/stajichlab/lshad003/wf_protein_space/scripts/step40a_lineage_spread.py"
E = [("import gzip, glob, os, csv, collections\n", "import gzip, glob, os, csv, collections, re\n"),
 ("and the bin's GTDB genus.", "and the genus of the cluster's winner (GTDB _A/_B suffix stripped; unassigned g__ not counted)."),
 ('SPC, GEN = {}, {}\nfor r in tsv(R + "step38/step38a_clusters.tsv"):\n    x = r["gtdb_classification"].split(";"); SPC[r["bin"]] = r["species_cluster"]; GEN[r["bin"]] = x[-2] if len(x) > 1 else "g__"\n',
  'SPC, GW = {}, {}\nfor r in tsv(R + "step38/step38a_clusters.tsv"):\n    SPC[r["bin"]] = r["species_cluster"]\n'
  '    if r["winner"] == "1":\n        x = r["gtdb_classification"].split(";"); GW[r["species_cluster"]] = re.sub(r"_[A-Z]+$", "", x[-2]) if len(x) > 1 else "g__"\n'
  'GEN = {b: GW.get(c, "g__") for b, c in SPC.items()}\n'
  'print("species clusters", len(GW), "| without a genus label", sum(1 for g in GW.values() if g == "g__"), "| genera", len(set(GW.values()) - {"g__"}), flush=True)\n'),
 ('        if b and b in SPC: nb += 1; sp[SPC[b]] += 1; ge[GEN[b]].add(AN.get(s, s))\n',
  '        if b and b in SPC:\n            nb += 1; sp[SPC[b]] += 1\n            if GEN[b] != "g__": ge[GEN[b]].add(AN.get(s, s))\n')]
t = open(P).read()
for old, new in E:
    if t.count(old) != 1: sys.exit("REFUSED: target found %d times: %s" % (t.count(old), old.strip()[:70]))
    t = t.replace(old, new)
open(P, "w").write(t)
print("patched", P)
