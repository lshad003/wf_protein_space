# Step 37e: spread of 95% EU clusters (members, metagenomes, animals, cohorts, distinct sequences), with a
# baseline of 41,114 random strict_final K clusters (all members; K members have no contig-eligibility call).
import os, random, subprocess, collections, statistics
W = "/bigdata/stajichlab/lshad003/wf_protein_space"; R = W + "/results/"; D = R + "step37e/"
OUT = D + "eu_cluster_spread.tsv"
if os.path.exists(OUT): raise SystemExit("REFUSING: " + OUT + " exists")
os.makedirs(D, exist_ok=True)
LOG = open(D + "step37e_summary.txt", "w")
def say(*a):
    t = "\t".join(str(x) for x in a); print(t, flush=True); LOG.write(t + "\n"); LOG.flush()
def tsv(p):
    with open(p) as fh:
        h = next(fh).rstrip("\n").split("\t")
        for l in fh: yield dict(zip(h, l.rstrip("\n").split("\t")))
stem = lambda m: m.split("__", 1)[0]
COH = {r["stem"]: r["cohort"] for r in tsv(W + "/metadata/samples_88_treatment.tsv")}
if len(COH) != 88 or any(s.startswith("UHM586") for s in COH): raise SystemExit("ABORT: sample set")
EU, K = set(), []
for r in tsv(R + "step34a_rep_origin_v2_final.tsv"):
    if r["strict_final"] == "1":
        if r["class4"] == "EU": EU.add(r["rep"])
        elif r["class4"] == "K": K.append(r["rep"])
if len(EU) != 41114 or len(K) != 1118691: raise SystemExit("ABORT: EU %d K %d" % (len(EU), len(K)))
random.seed(3701); KS = set(random.sample(sorted(K), 41114)); del K
FR = {r["family_rep"] for r in tsv(R + "step34c2c_strict_v2_families.tsv") if r["recurrent"] == "1" and r["excluded"] == "0"}
FAM = {r["rep"]: r["family_rep"] for r in tsv(R + "step34c_strict_eu_nmpfams2.tsv") if r["rep"] in EU}
REC = {r for r, f in FAM.items() if f in FR}
say("EU reps", len(EU), "with family", len(FAM), "recurrent families", len(FR), "EU reps in recurrent families", len(REC))
if len(FR) != 4509: raise SystemExit("ABORT: recurrent families")
M = {k: collections.defaultdict(list) for k in ("EU_strict", "EU_all", "K_all")}
for r in tsv(R + "step34h/strict_members.tsv"):
    if r["rep"] in EU and r["strict"] == "1" and stem(r["member"]) in COH: M["EU_strict"][r["rep"]].append(r["member"])
with open(R + "clusters_95_n88.tsv") as fh:
    for l in fh:
        a, m = l.rstrip("\n").split("\t")
        if (a in EU or a in KS) and stem(m) in COH: M["EU_all" if a in EU else "K_all"][a].append(m)
for k, v in M.items(): say(k, "clusters with >= 1 member in the 88", len(v), "members", sum(len(x) for x in v.values()))
ids = sorted({m for v in M["EU_strict"].values() for m in v} | EU)
with open(D + "eu_ids.txt", "w") as o: o.write("\n".join(ids) + "\n")
rc = subprocess.run(["samtools", "faidx", W + "/catalog/db/LsPS_AA_all.fasta.gz", "-r", D + "eu_ids.txt",
                     "-o", D + "eu_seqs.faa"]).returncode
if rc: raise SystemExit("ABORT: samtools faidx exit %d" % rc)
SEQ, cur = {}, None
with open(D + "eu_seqs.faa") as fh:
    for l in fh:
        if l[0] == ">": cur = l[1:].split()[0]; SEQ[cur] = []
        else: SEQ[cur].append(l.strip())
SEQ = {k: "".join(v).rstrip("*") for k, v in SEQ.items()}
if set(SEQ) != set(ids): raise SystemExit("ABORT: %d sequences missing" % len(set(ids) - set(SEQ)))
say("EU sequences fetched", len(SEQ))
def spread(rep, ms, seq):
    st = {stem(m) for m in ms}; an = {s.split(".", 1)[0] for s in st}
    x = {"members": len(ms), "metagenomes": len(st), "animals": len(an), "cohorts": len({COH[s] for s in st})}
    if seq:
        c = collections.Counter(SEQ[m] for m in ms); sa = collections.defaultdict(set)
        for m in ms: sa[SEQ[m]].add(stem(m).split(".", 1)[0])
        x.update({"distinct_seq": len(c), "distinct_seq_2plus_animals": sum(len(v) >= 2 for v in sa.values()),
                  "top_seq_share": max(c.values()) / len(ms), "rep_seq_share": c.get(SEQ[rep], 0) / len(ms)})
    return x
S = {k: {r: spread(r, ms, k == "EU_strict") for r, ms in v.items()} for k, v in M.items()}
S["EU_strict_recurrent"] = {r: x for r, x in S["EU_strict"].items() if r in REC}
EDGE = {"members": (1, 3, 6, 11, 21, 51, 101), "metagenomes": (1, 2, 3, 5, 10, 20, 40), "animals": (1, 2, 3, 5, 10, 20, 40),
        "cohorts": (1, 2, 3), "distinct_seq": (1, 2, 3, 6, 11)}
def lab(v, e):
    i = max(j for j in range(len(e)) if e[j] <= v)
    return (">=%d" % e[i]) if i == len(e) - 1 else (str(e[i]) if e[i + 1] - e[i] == 1 else "%d-%d" % (e[i], e[i + 1] - 1))
SETS = ("EU_strict", "EU_strict_recurrent", "EU_all", "K_all")
with open(D + "step37e_distributions.tsv", "w") as o:
    o.write("set\tmetric\tbin\tclusters\tpct\n")
    for k in SETS:
        for met, e in EDGE.items():
            if met not in next(iter(S[k].values())): continue
            c = collections.Counter(lab(x[met], e) for x in S[k].values())
            for b in sorted(c, key=lambda b: int(b.lstrip(">=").split("-")[0])):
                o.write("%s\t%s\t%s\t%d\t%.2f\n" % (k, met, b, c[b], 100.0 * c[b] / len(S[k])))
say("== set, clusters, median members / metagenomes / animals, % >= 10 animals, % 3 cohorts, "
    "% 1 distinct seq, % top sequence >= 90% of members")
for k in SETS:
    v = list(S[k].values()); n = len(v); md = lambda f: statistics.median(x[f] for x in v)
    row = [k, n, md("members"), md("metagenomes"), md("animals"), "%.2f" % (100.0 * sum(x["animals"] >= 10 for x in v) / n),
           "%.2f" % (100.0 * sum(x["cohorts"] == 3 for x in v) / n)]
    if "distinct_seq" in v[0]:
        row += ["%.2f" % (100.0 * sum(x["distinct_seq"] == 1 for x in v) / n), "%.2f" % (100.0 * sum(x["top_seq_share"] >= 0.9 for x in v) / n)]
    say(*row)
say("== EU_strict: animals bin x distinct sequences bin (clusters)")
ct = collections.Counter((lab(x["animals"], EDGE["animals"]), lab(x["distinct_seq"], EDGE["distinct_seq"])) for x in S["EU_strict"].values())
cols = sorted({b for _, b in ct}, key=lambda b: int(b.lstrip(">=").split("-")[0]))
say("animals", *cols)
for a in sorted({a for a, _ in ct}, key=lambda b: int(b.lstrip(">=").split("-")[0])): say(a, *[ct[(a, b)] for b in cols])
F = ("members", "metagenomes", "animals", "cohorts", "distinct_seq", "distinct_seq_2plus_animals", "top_seq_share", "rep_seq_share")
with open(OUT, "w") as o:
    o.write("rep\tfamily30\trecurrent_family\t" + "\t".join(F) + "\tall_members\tall_animals\n")
    for r in sorted(S["EU_strict"], key=lambda r: (-S["EU_strict"][r]["animals"], -S["EU_strict"][r]["members"], r)):
        x = S["EU_strict"][r]; a = S["EU_all"].get(r, {})
        o.write("\t".join(map(str, [r, FAM.get(r, "-"), int(r in REC)] + [("%.3f" % x[f]) if "share" in f else x[f] for f in F]
                              + [a.get("members", 0), a.get("animals", 0)])) + "\n")
say("== top 15 EU clusters by animals: " + ", ".join(F))
for l in open(OUT).readlines()[1:16]: say(*l.rstrip("\n").split("\t"))
LOG.close()
