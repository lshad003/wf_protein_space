# Patch 39m: (1) Cas regex matched "helicase"; require cas/cse/csy/crispr at a token start. (2) aa excludes the stop
# codon. (3) list every gene from 195 to 210 kb to show the Cse2 slot. Refuses unless each target occurs exactly once.
P = "/bigdata/stajichlab/lshad003/wf_protein_space/scripts/step39m_element_cas_taxonomy.py"
t = open(P).read()
WIN = '''say("== every gene 195,000 to 210,000 bp: start, end, strand, aa, class, rep95, Pfam, Preferred_name, Description")
for s, e, st, r, c in sorted(G):
    if 195000 <= s <= 210000:
        m = EM.get(r, {}); say(s, e, st, (e - s + 1) // 3 - 1, c, r, ",".join(sorted(PF.get(r, set()))) or "-", m.get("Preferred_name", "-"), m.get("Description", "-")[:60])
out.close()'''
E = [(r'CAS = re.compile(r"cas|crispr|cse|csy", re.I)', r'CAS = re.compile(r"(^|[\s,(/])(cas\d|cas[a-e]\b|cas_|cse\d|csy|crispr)", re.I)'),
     ("(e - s + 1) // 3, c, r,", "(e - s + 1) // 3 - 1, c, r,"),
     ("out.close()", WIN)]
for a, b in E:
    n = t.count(a)
    if n != 1: raise SystemExit("REFUSED: %d copies of %s; nothing written" % (n, a))
for a, b in E: t = t.replace(a, b)
open(P, "w").write(t)
print("patched", P)
