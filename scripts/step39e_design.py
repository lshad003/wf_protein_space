# Step 39e: Step 39d element presence joined to the design. Class per sample from distinct element clusters found
# (pct of the 493 on UHM102.35766__k141_87129): A >= 99%, B-like 40 to < 99% (observed 40.0 to 79.5), partial > 0 and
# < 40% (observed 3.0 to 16.4), absent 0. Froglet class = class of its highest-pct sample. WF22: per animal by month
# (wf22_design.tsv) with stem series (first 3 digits of the suffix, a run proxy until a run column is found).
# WF23/WF24: froglets by egg mass and tank (wf23_wf24_sequenced_metadata.tsv). Tanks are not replicates: counts only.
import csv, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; D = W + "/results/step39/"
P = {}
for l in open(D + "step39d_element_presence.txt"):
    f = l.rstrip("\n").split("\t")
    if len(f) >= 9 and f[0].startswith("UHM"): P[f[0]] = (int(f[4]), float(f[5]))
def cls(p): return "A" if p >= 99 else "B-like" if p >= 40 else "partial" if p > 0 else "absent"
out = open(D + "step39e_design.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); out.write(t + "\n")
w22 = [r for r in csv.DictReader(open(W + "/metadata/wf22_design.tsv"), delimiter="\t")]
say("WF22 design rows", len(w22), "in 39d", sum(r["stem"] in P for r in w22))
by = collections.defaultdict(list)
for r in w22:
    if r["stem"] in P: by[r["animal"]].append(r)
say("== WF22 animal, egg_mass, treatment, month:series:class(n)")
for a in sorted(by, key=lambda a: (by[a][0]["egg_mass"], a)):
    rs = sorted(by[a], key=lambda r: (len(r["month"]), r["month"]))
    say(a, "EM" + rs[0]["egg_mass"], rs[0]["treatment"],
        *["m%s:%s:%s(%d)" % (r["month"], r["stem"].split(".")[1][:3], cls(P[r["stem"]][1]), P[r["stem"]][0]) for r in rs])
car = {a for a, rs in by.items() if any(P[r["stem"]][1] >= 40 for r in rs)}
say("== WF22 samples: month, series, class, n samples (all animals | carrier animals only, %d)" % len(car))
t = collections.Counter((r["month"], r["stem"].split(".")[1][:3], cls(P[r["stem"]][1])) for rs in by.values() for r in rs)
tc = collections.Counter((r["month"], r["stem"].split(".")[1][:3], cls(P[r["stem"]][1])) for a in car for r in by[a])
for k in sorted(t): say(*k, t[k], tc.get(k, 0))
m = list(csv.DictReader(open(W + "/metadata/wf23_wf24_sequenced_metadata.tsv"), delimiter="\t"))
mm = [r for r in m if r["stem"] in P]
say("WF23/WF24 metadata rows", len(m), "in 39d", len(mm), "| 39d WF23/24 stems without metadata:",
    ",".join(sorted(s for s in P if s.split(".")[0] not in {r["animal"] for r in m} and not s.split(".")[1].startswith(("108", "357")))) or "none")
say("== cohort, egg_mass, tank, froglets, A, B-like, partial, absent, metamorphosis dates (min..max)")
g = collections.defaultdict(list)
for r in mm: g[(r["wf_year"], r["egg_mass"], r["tank"])].append(r)
for k in sorted(g):
    c = collections.Counter(cls(P[r["stem"]][1]) for r in g[k]); d = sorted(r["metamorphosis_date"] for r in g[k])
    say(*k, len(g[k]), c["A"], c["B-like"], c["partial"], c["absent"], "%s..%s" % (d[0], d[-1]))
say("== cohort, egg_mass, treatment, froglets, B-like, partial, absent")
g = collections.defaultdict(list)
for r in mm: g[(r["wf_year"], r["egg_mass"], r["treatment"])].append(r)
for k in sorted(g):
    c = collections.Counter(cls(P[r["stem"]][1]) for r in g[k])
    say(*k, len(g[k]), c["B-like"], c["partial"], c["absent"])
out.close()
