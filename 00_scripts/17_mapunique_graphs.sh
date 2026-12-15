#!/bin/bash
#SBATCH --job-name=prop
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/home/plstenge/coprolites_comparison/00_scripts/17_mapunique_graphs.out
#SBATCH --error=/home/plstenge/coprolites_comparison/00_scripts/17_mapunique_graphs.err
set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate multimap          # ou l'env utilise precedemment

cd /home/plstenge/coprolites_comparison/10_multimap
mkdir -p proportions
echo "python: $(which python3)"
echo "fichiers: $(ls *.read_assignments.tsv | wc -l)"
ls *.read_assignments.tsv

cat > proportions/proportions.py <<'EOF'
import glob, os, collections, csv, sys

SCOPES = ["all", "plants", "mammals"]
files = sorted(glob.glob("*.read_assignments.tsv"))
if not files:
    sys.exit("ERREUR: aucun *.read_assignments.tsv dans " + os.getcwd())
samples = [f.split(".")[0] for f in files]
genus = lambda s: s.split("_")[0]

def new():
    return dict(uniq=collections.Counter(), multi_any=collections.Counter(),
                multi_frac=collections.Counter(), sets=collections.Counter(),
                uniq_g=collections.Counter(), multi_g=collections.Counter(), n_u=0, n_m=0)

stats = {sc: {S: new() for S in samples} for sc in SCOPES}
for f, S in zip(files, samples):
    n = 0
    with open(f) as fh:
        header = next(fh)
        for l in fh:
            p = l.rstrip("\n").split("\t")
            if len(p) < 6: continue
            sc, st, sset = p[0], p[2], p[3]
            if sc not in stats: continue
            d = stats[sc][S]; sps = sset.split("|"); n += 1
            if st == "unique":
                d["n_u"] += 1; d["uniq"][sps[0]] += 1; d["uniq_g"][genus(sps[0])] += 1
            else:
                d["n_m"] += 1; d["sets"][sset] += 1
                for s in sps:
                    d["multi_any"][s] += 1; d["multi_frac"][s] += 1/len(sps)
                for g in set(genus(s) for s in sps): d["multi_g"][g] += 1
    print(S, "lignes lues:", n, flush=True)

for sc in SCOPES:
    with open(f"proportions/species_proportions_{sc}.tsv", "w") as o:
        w = csv.writer(o, delimiter="\t")
        w.writerow(["sample","species","reads_unique","pct_of_unique","reads_multimap_any",
                    "pct_of_multimap","reads_multimap_fractional","pct_of_mapped_unique_plus_frac",
                    "reads_total_any","reads_mapped_total","n_unique_total","n_multimap_total"])
        for S in samples:
            d = stats[sc][S]; nu, nm = d["n_u"], d["n_m"]; tot = nu + nm
            if tot == 0: continue
            for s in sorted(set(d["uniq"]) | set(d["multi_any"]),
                            key=lambda x: -(d["uniq"][x] + d["multi_frac"][x])):
                u, m, mf = d["uniq"][s], d["multi_any"][s], d["multi_frac"][s]
                w.writerow([S, s, u, f"{100*u/max(nu,1):.2f}", m, f"{100*m/max(nm,1):.2f}",
                            f"{mf:.1f}", f"{100*(u+mf)/tot:.2f}", u+m, tot, nu, nm])
    with open(f"proportions/genus_proportions_{sc}.tsv", "w") as o:
        w = csv.writer(o, delimiter="\t")
        w.writerow(["sample","genus","reads_unique_genus","pct_of_mapped","reads_multimap_genus_involved"])
        for S in samples:
            d = stats[sc][S]; tot = d["n_u"] + d["n_m"]
            if tot == 0: continue
            for g in sorted(set(d["uniq_g"]) | set(d["multi_g"]), key=lambda x: -d["uniq_g"][x]):
                w.writerow([S, g, d["uniq_g"][g], f"{100*d['uniq_g'][g]/tot:.2f}", d["multi_g"][g]])
    with open(f"proportions/multimap_sets_{sc}.tsv", "w") as o:
        w = csv.writer(o, delimiter="\t")
        w.writerow(["sample","species_set","n_species","reads","pct_of_multimap"])
        for S in samples:
            d = stats[sc][S]
            for k, v in d["sets"].most_common():
                w.writerow([S, k, k.count("|")+1, v, f"{100*v/d['n_m']:.2f}"])
print("tables ecrites", flush=True)

try:
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sc = "all"; TOP = 12
    tot_sp = collections.Counter()
    for S in samples:
        for s, v in stats[sc][S]["uniq"].items(): tot_sp[s] += v
    top = [s for s, _ in tot_sp.most_common(TOP)]
    fig, axes = plt.subplots(1, 2, figsize=(14, 5), sharey=True)
    cmap = plt.get_cmap("tab20")
    for ax, key, title in zip(axes, ["uniq", "multi_frac"],
                              ["Reads uniques", "Reads multimap (fractionnel 1/n)"]):
        bottom = [0]*len(samples)
        for i, s in enumerate(top + ["Autres"]):
            vals = []
            for S in samples:
                d = stats[sc][S]; tot = sum(d[key].values()) or 1
                v = d[key][s] if s != "Autres" else sum(x for k, x in d[key].items() if k not in top)
                vals.append(100*v/tot)
            ax.bar(samples, vals, bottom=bottom, label=s, color=cmap(i % 20))
            bottom = [b+v for b, v in zip(bottom, vals)]
        ax.set_title(title); ax.set_ylabel("% des reads")
    axes[1].legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8)
    plt.tight_layout(); plt.savefig("proportions/species_stacked_all.png", dpi=200)
    print("figure ecrite")
except Exception as e:
    print("figure ignoree:", repr(e))
EOF

python3 proportions/proportions.py 2>&1 | tee proportions/proportions.log
ls -lh proportions
column -t -s$'\t' proportions/species_proportions_all.tsv | head -30
