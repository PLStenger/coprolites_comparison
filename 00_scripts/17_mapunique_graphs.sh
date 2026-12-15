#!/bin/bash
# usage: bash 11_proportions.sh   (dans 10_multimap)
set -euo pipefail
cd /home/plstenge/coprolites_comparison/10_multimap
mkdir -p proportions

python3 - <<'EOF'
import glob, os, collections, csv
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCOPES = ["all", "plants", "mammals"]
files = sorted(glob.glob("*.read_assignments.tsv"))
samples = [f.split(".")[0] for f in files]
genus = lambda s: s.split("_")[0]

# stats[scope][sample] = dict
stats = {sc: {} for sc in SCOPES}
for f, S in zip(files, samples):
    for sc in SCOPES:
        stats[sc][S] = dict(uniq=collections.Counter(),       # reads uniques par espece
                            multi_any=collections.Counter(),  # reads multimap impliquant l'espece
                            multi_frac=collections.Counter(), # 1/n par espece
                            sets=collections.Counter(),       # combinaisons d'especes
                            uniq_g=collections.Counter(), multi_g=collections.Counter(),
                            n_u=0, n_m=0)
    with open(f) as fh:
        next(fh)
        for l in fh:
            p = l.rstrip("\n").split("\t")
            if len(p) < 6: continue
            sc, read, st, sset = p[0], p[1], p[2], p[3]
            if sc not in stats: continue
            d = stats[sc][S]; sps = sset.split("|")
            if st == "unique":
                d["n_u"] += 1; d["uniq"][sps[0]] += 1; d["uniq_g"][genus(sps[0])] += 1
            else:
                d["n_m"] += 1; d["sets"][sset] += 1
                for s in sps:
                    d["multi_any"][s] += 1; d["multi_frac"][s] += 1/len(sps)
                for g in set(genus(s) for s in sps): d["multi_g"][g] += 1

# ---- tables par espece
for sc in SCOPES:
    with open(f"proportions/species_proportions_{sc}.tsv", "w") as o:
        w = csv.writer(o, delimiter="\t")
        w.writerow(["sample","species","reads_unique","pct_of_unique","reads_multimap_any",
                    "pct_of_multimap_any","reads_multimap_fractional","pct_of_mapped_unique+frac",
                    "reads_total_any","reads_mapped_total","n_unique_total","n_multimap_total"])
        for S in samples:
            d = stats[sc][S]; nu, nm = d["n_u"], d["n_m"]; tot = nu + nm
            if tot == 0: continue
            allsp = set(d["uniq"]) | set(d["multi_any"])
            for s in sorted(allsp, key=lambda x: -(d["uniq"][x] + d["multi_frac"][x])):
                u, m, mf = d["uniq"][s], d["multi_any"][s], d["multi_frac"][s]
                w.writerow([S, s, u, f"{100*u/max(nu,1):.2f}", m, f"{100*m/max(nm,1):.2f}",
                            f"{mf:.1f}", f"{100*(u+mf)/tot:.2f}", u+m, tot, nu, nm])
    # ---- tables par genre
    with open(f"proportions/genus_proportions_{sc}.tsv", "w") as o:
        w = csv.writer(o, delimiter="\t")
        w.writerow(["sample","genus","reads_unique_genus","pct_of_mapped","reads_multimap_genus_involved"])
        for S in samples:
            d = stats[sc][S]; tot = d["n_u"] + d["n_m"]
            if tot == 0: continue
            for g in sorted(set(d["uniq_g"]) | set(d["multi_g"]), key=lambda x: -d["uniq_g"][x]):
                w.writerow([S, g, d["uniq_g"][g], f"{100*d['uniq_g'][g]/tot:.2f}", d["multi_g"][g]])
    # ---- combinaisons multimap
    with open(f"proportions/multimap_sets_{sc}.tsv", "w") as o:
        w = csv.writer(o, delimiter="\t")
        w.writerow(["sample","species_set","n_species","reads","pct_of_multimap"])
        for S in samples:
            d = stats[sc][S]
            for k, v in d["sets"].most_common():
                w.writerow([S, k, k.count("|")+1, v, f"{100*v/d['n_m']:.2f}"])

# ---- figure : barres empilees (scope all), uniques vs multimap fractionnel
sc = "all"; TOP = 12
tot_sp = collections.Counter()
for S in samples:
    for s, v in stats[sc][S]["uniq"].items(): tot_sp[s] += v
top = [s for s, _ in tot_sp.most_common(TOP)]
fig, axes = plt.subplots(1, 2, figsize=(14, 5), sharey=True)
cmap = plt.get_cmap("tab20")
for ax, key, title in zip(axes, ["uniq", "multi_frac"], ["Reads uniques", "Reads multimap (fractionnel 1/n)"]):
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
print("OK ->", os.getcwd() + "/proportions")
EOF

echo "--- resume (all) ---"
column -t -s$'\t' proportions/species_proportions_all.tsv | head -30
