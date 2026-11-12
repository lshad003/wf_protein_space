# Step 39h: share of recurrent strict-EU clusters that the element carries. Step 37b gene table rows whose rep95 is
# strict-final EU (rep_strict_final_EU); froglet = animal column of wf22_design.tsv / wf23_wf24_sequenced_metadata.tsv.
# Per strict-EU rep95: froglets and cohorts with >= 1 member gene. Recurrent = >= 10 froglets; also >= 10 froglets in
# >= 2 cohorts. Element clusters = rep95 of the genes on UHM102.35766__k141_87129. Same at the family30 level (froglets
# pooled over a family's rep95). Prints the rep_strict_final_EU values seen so the truth test can be checked.
import gzip, csv, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step39/"
S0, C0 = "UHM102.35766", "k141_87129"; GTAB = R + "step37/gene_table.tsv.gz"
AN, CO = {}, {}
for r in csv.DictReader(open(W + "/metadata/wf22_design.tsv"), delimiter="\t"): AN[r["stem"]] = r["animal"]; CO[r["stem"]] = "WF22"
for r in csv.DictReader(open(W + "/metadata/wf23_wf24_sequenced_metadata.tsv"), delimiter="\t"):
    AN[r["stem"]] = r["animal"]; CO[r["stem"]] = r["wf_year"]
TRUE = {"1", "true", "True", "TRUE", "yes", "Y"}
vals = collections.Counter(); fro = collections.defaultdict(set); coh = collections.defaultdict(set)
fam = {}; E = set(); nostem = set()
with gzip.open(GTAB, "rt") as fh:
    ix = {k: i for i, k in enumerate(next(fh).rstrip("\n").split("\t"))}
    for l in fh:
        f = l.rstrip("\n").split("\t"); r = f[ix["rep95"]]; v = f[ix["rep_strict_final_EU"]]; vals[v] += 1
        if f[0] == S0 and f[1] == C0: E.add(r)
        if v not in TRUE: continue
        if f[0] not in AN: nostem.add(f[0]); continue
        fro[r].add(AN[f[0]]); coh[r].add(CO[f[0]])
        if f[ix["family30"]] not in ("", "-", "NA"): fam[r] = f[ix["family30"]]
out = open(D + "step39h_recurrence_share.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); out.write(t + "\n")
say("rep_strict_final_EU values (gene rows):", dict(vals.most_common(5)), "| stems without design row:", len(nostem))
say("element rep95", len(E), "| of which strict-EU", len(E & set(fro)))
say("level", "criterion", "recurrent", "on element", "pct on element")
for name, test in (("ge10_froglets", lambda r: len(fro[r]) >= 10), ("ge10_froglets_ge2_cohorts", lambda r: len(fro[r]) >= 10 and len(coh[r]) >= 2)):
    rec = [r for r in fro if test(r)]; e = sum(r in E for r in rec)
    say("rep95", name, len(rec), e, "%.2f" % (100.0 * e / len(rec)) if rec else "NA")
FF = collections.defaultdict(set); FC = collections.defaultdict(set); FE = set()
for r, F in fam.items():
    FF[F] |= fro[r]; FC[F] |= coh[r]
    if r in E: FE.add(F)
for name, test in (("ge10_froglets", lambda F: len(FF[F]) >= 10), ("ge10_froglets_ge2_cohorts", lambda F: len(FF[F]) >= 10 and len(FC[F]) >= 2)):
    rec = [F for F in FF if test(F)]; e = sum(F in FE for F in rec)
    say("family30", name, len(rec), e, "%.2f" % (100.0 * e / len(rec)) if rec else "NA")
say("strict-EU rep95 total", len(fro), "| with family30", len(fam), "| families", len(FF))
out.close()
