# Step 44c: Patrick Q5 at 30%. Summarizes Step 44b (MMseqs2 13-45111, -s 7.5, E <= 1e-3, alignment-mode 3; identity =
# matches / alignment length) for the 41,114 strict EU reps against K and KWP reps. Criteria: (a) any hit at E <= 1e-3;
# (b) identity >= 30% with >= 50% coverage of both proteins; (c) identity >= 30% with >= 80% coverage of the EU protein.
# Targets: all K and KWP reps; strict_final reps only; K; KWP. For all EU reps, the 2,110 positive controls (Step 44a),
# the rest, and EU length bins. Also lists hits of the Cse2-slot EU rep and writes best hits under (b).
import csv, collections
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step44/"
EU, STRICT, CL = set(), set(), {}
for r in csv.DictReader(open(R + "step34a_rep_origin_v2_final.tsv"), delimiter="\t"):
    if r["strict_final"] == "1":
        STRICT.add(r["rep"])
        if r["class4"] == "EU": EU.add(r["rep"])
    if r["class4"] in ("K", "KWP"): CL[r["rep"]] = r["class4"]
PC = {l.strip() for l in open(D + "pos_controls_50fam_K.txt") if l.strip()}
LEN = {}; cur = None
for l in open(D + "q_eu.faa"):
    if l[0] == ">": cur = l[1:].strip(); LEN[cur] = 0
    else: LEN[cur] += len(l.strip())
CRIT = ("a_any_E1e-3", "b_id30_cov50both", "c_id30_qcov80"); CSE2 = "UHM45.35758__k141_100597_236"
H = {c: collections.defaultdict(set) for c in CRIT}; BEST = {}; NR = 0; CR = []
for l in open(D + "step44b_eu_vs_known.tsv"):
    q, t, pid, aln, qs, qe, ql, ts, te, tl, ev, bits = l.rstrip("\n").split("\t"); NR += 1
    pid = float(pid); qc = (int(qe) - int(qs) + 1) / int(ql); tc = (int(te) - int(ts) + 1) / int(tl)
    ok = (True, pid >= 30 and qc >= 0.5 and tc >= 0.5, pid >= 30 and qc >= 0.8)
    for c, o in zip(CRIT, ok):
        if o:
            H[c]["all"].add(q); H[c][CL.get(t, "?")].add(q)
            if t in STRICT: H[c]["strict"].add(q)
    if ok[1] and (q not in BEST or float(bits) > BEST[q][0]): BEST[q] = (float(bits), t, pid, qc, tc, CL.get(t, "?"), ev)
    if q == CSE2: CR.append((float(bits), t, pid, round(qc, 2), round(tc, 2), ev, CL.get(t, "?")))
def lb(n): return "<100aa" if n < 100 else "100-199aa" if n < 200 else ">=200aa"
BINS = ("<100aa", "100-199aa", ">=200aa"); NB = collections.Counter(lb(n) for n in LEN.values())
Q = set(LEN); PCQ = PC & Q
out = open(D + "step44c_q5_30pct.txt", "w")
def say(*a):
    t = "\t".join(str(v) for v in a); print(t, flush=True); out.write(t + "\n")
def pc(a, b): return "%.2f" % (100.0 * a / b) if b else "NA"
say("strict EU reps", len(EU), "| in query file", len(Q), "| hit rows", NR, "| positive controls in query", len(PCQ), "| EU length bins", dict(NB))
say("criterion", "targets", "EU reps with hit", "% of all", "controls %", "non-controls %", *["%s %%" % b for b in BINS])
for c in CRIT:
    for ts in ("all", "strict", "K", "KWP"):
        S = H[c][ts] & Q
        say(c, ts, len(S), pc(len(S), len(Q)), pc(len(S & PCQ), len(PCQ)), pc(len(S - PCQ), len(Q - PCQ)),
            *[pc(sum(1 for q in S if lb(LEN[q]) == b), NB[b]) for b in BINS])
say("== Cse2-slot EU rep", CSE2, "hits (bits, target, identity, qcov, tcov, E, class):", sorted(CR, reverse=True)[:5] or "none")
with open(D + "step44c_best_hits_b.tsv", "w") as o:
    o.write("query\tbits\ttarget\tidentity\tqcov\ttcov\ttarget_class\tevalue\tpositive_control\n")
    for q in sorted(BEST):
        b, t, p, qc, tc, k, ev = BEST[q]; o.write("%s\t%.0f\t%s\t%.1f\t%.2f\t%.2f\t%s\t%s\t%d\n" % (q, b, t, p, qc, tc, k, ev, q in PC))
out.close()
