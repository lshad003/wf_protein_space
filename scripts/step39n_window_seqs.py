# Step 39n: protein sequences of the unannotated genes in the element's Cas window (UHM102.35766 k141_87129, minus-strand
# run 199,158 to 210,311), from the Prodigal protein FASTA (read only). For sensitive homology search (HHpred) of the
# 161-aa EU in the Cse2 slot between Cse1 and Cas7. Keyed by gene start from Step 39m. Output results/step39/step39n_window.faa
import gzip, os
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; S0, C0 = "UHM102.35766", "k141_87129"
P = W + "/catalog/by_assembly_new/" + S0 + ".aa.fa.gz"
if not os.path.exists(P): P = "/bigdata/stajichlab/shared/projects/Herptile/Metagenome/Fecal/Proteins/by_assembly/" + S0 + ".aa.fa.gz"
WANT = {203603: "cse2_slot_EU", 201448: "cas5_cas6e_EU", 205620: "cas3_cse1_EU", 208716: "up1_EU", 209250: "up2_EU", 209799: "up3_EU", 199343: "fic_down_GU", 199158: "fic_down2_EU"}
seq, keep, got = [], None, {}
with gzip.open(P, "rt") as fh:
    for l in fh:
        if l[0] == ">":
            if keep: got[keep] = "".join(seq).rstrip("*")
            f = l[1:].split(" # "); keep = None; seq = []; g = f[0].strip()
            if g.rsplit("_", 1)[0] == C0 and int(f[1]) in WANT: keep = (int(f[1]), int(f[2]), f[3], g)
        elif keep: seq.append(l.strip())
if keep: got[keep] = "".join(seq).rstrip("*")
out = open(W + "/results/step39/step39n_window.faa", "w")
for k in sorted(got, reverse=True):
    t = ">%s__%s %s %d-%d strand %s %d aa\n%s\n" % (S0, k[3], WANT[k[0]], k[0], k[1], k[2], len(got[k]), got[k])
    print(t, end=""); out.write(t)
out.close()
print("found", len(got), "of", len(WANT))
