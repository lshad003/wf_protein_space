# Guarded in-place edit of step40a_lineage_spread.py and step40b_matched_spread.py: add genera supported by members
# from >= 2 froglets (genera_ge2f), so a single misbinned contig cannot make a rep multi-genus. Refuses unless every
# target string occurs exactly once; writes nothing on refusal.
import sys
S = "/bigdata/stajichlab/lshad003/wf_protein_space/scripts/"
E = {"step40a_lineage_spread.py": [
 ("    fr, co, sp, ge, nb = set(), set(), collections.Counter(), set(), 0\n",
  "    fr, co, sp, ge, nb = set(), set(), collections.Counter(), collections.defaultdict(set), 0\n"),
 ("        if b and b in SPC: nb += 1; sp[SPC[b]] += 1; ge.add(GEN[b])\n",
  "        if b and b in SPC: nb += 1; sp[SPC[b]] += 1; ge[GEN[b]].add(AN.get(s, s))\n"),
 ("    n2 = sum(1 for v in sp.values() if v >= 2); k = (c, fb(len(fr)))\n",
  "    n2 = sum(1 for v in sp.values() if v >= 2); g2 = sum(1 for v in ge.values() if len(v) >= 2); k = (c, fb(len(fr)))\n"),
 ('S[k]["gen2"] += len(ge) >= 2\n', 'S[k]["gen2"] += len(ge) >= 2; S[k]["gen2f"] += g2 >= 2\n'),
 ('\\tgenera\\tspecies_list\\n")\n', '\\tgenera\\tgenera_ge2f\\tspecies_list\\n")\n'),
 ('"%s\\t%s\\t%d\\t%d\\t%d\\t%d\\t%d\\t%d\\t%d\\t%s\\n" % (rep, c, len(mem), nb, len(fr), len(co), len(sp), n2, len(ge), ",".join(sorted(sp)))',
  '"%s\\t%s\\t%d\\t%d\\t%d\\t%d\\t%d\\t%d\\t%d\\t%d\\t%s\\n" % (rep, c, len(mem), nb, len(fr), len(co), len(sp), n2, len(ge), g2, ",".join(sorted(sp)))'),
 ('"pct_ge2_genera", "median_binned_member_frac")', '"pct_ge2_genera", "pct_ge2_genera_ge2_froglets", "median_binned_member_frac")'),
 ('p("sp1"), p("sp2"), p("sp2s"), p("gen2"),\n', 'p("sp1"), p("sp2"), p("sp2s"), p("gen2"), p("gen2f"),\n')],
 "step40b_matched_spread.py": [
 ('x["gen2"] += int(r["genera"]) >= 2\n', 'x["gen2"] += int(r["genera"]) >= 2; x["gen2f"] += int(r["genera_ge2f"]) >= 2\n'),
 ('"pct_ge2_genera")\n', '"pct_ge2_genera", "pct_ge2_genera_ge2_froglets")\n'),
 ('for m in ("sp1", "sp2s", "gen2")])\n', 'for m in ("sp1", "sp2s", "gen2", "gen2f")])\n'),
 ('for m in ("sp1", "sp2s", "gen2"):\n', 'for m in ("sp1", "sp2s", "gen2", "gen2f"):\n')]}
new = {}
for f, eds in E.items():
    t = open(S + f).read()
    for old, rep in eds:
        if t.count(old) != 1: sys.exit("REFUSED: %s: target found %d times: %s" % (f, t.count(old), old.strip()[:70]))
        t = t.replace(old, rep)
    new[f] = t
for f, t in new.items(): open(S + f, "w").write(t)
print("patched", ", ".join(new))
