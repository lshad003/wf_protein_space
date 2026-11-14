# Patch step45b_gtdbtk.sh: GTDB-Tk 2.8.0 has no --skip_ani_screen (it runs its own ANI step). Refuses unless each target occurs once.
P = "/bigdata/stajichlab/lshad003/wf_protein_space/scripts/step45b_gtdbtk.sh"; t = open(P).read()
E = [(" --pplacer_cpus 1 --skip_ani_screen ||", " --pplacer_cpus 1 ||"),
     ("(--skip_ani_screen: species calls still use", "(GTDB-Tk 2.8.0 runs its own ANI step; species calls use")]
for a, b in E:
    n = t.count(a)
    if n != 1: raise SystemExit("REFUSED: %d copies of %s; nothing written" % (n, a))
for a, b in E: t = t.replace(a, b)
open(P, "w").write(t); print("patched", P)
