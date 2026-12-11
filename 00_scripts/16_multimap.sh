#!/bin/bash
#SBATCH --job-name=16_multimap
#SBATCH --cpus-per-task=36
#SBATCH -p smp
#SBATCH --mem=1000G
#SBATCH --mail-user=pierrelouis.stenger@gmail.com
#SBATCH --mail-type=ALL
#SBATCH --error="/home/plstenge/coprolites_comparison/00_scripts/09_kraken_following.err"
#SBATCH --output="/home/plstenge/coprolites_comparison/00_scripts/09_kraken_following.out"

#set -euo pipefail

#conda create -n multimap -c conda-forge -c bioconda \
#  bwa samtools flash seqkit seqtk bbmap python=3.11

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate multimap

for t in bwa samtools flash seqkit seqtk bbduk.sh python3 awk; do
  command -v $t >/dev/null || { echo "OUTIL MANQUANT: $t" >&2; exit 1; }
done

FASTP_DIR=/home/plstenge/coprolites_comparison/06_fastp
OUT=/home/plstenge/coprolites_comparison/10_multimap
GENOMES_DIR=/home/plstenge/genomes
SAMPLES="cop408 cop410 cop412 cop414 cop417"
THREADS=${SLURM_CPUS_PER_TASK:-16}
MIN_LEN=50; MIN_ID=90; MIN_COV=80
[ -d "$GENOMES_DIR" ] || { echo "GENOMES_DIR introuvable" >&2; exit 1; }
# genomes supplementaires (fasta bwa-indexe), format "Nom|chemin|groupe"
EXTRA_GENOMES=(
 "Aegilops_comosa|/storage/groups/gdec/shared/aegilops_comosa/pi551049/AeComosa_PI551049_v1.genome.fa|plant"
)
MAMMALS="Alces_alces Bos_taurus Canis_lupus Canis_lupus_familiaris Capra_aegagrus Capra_hircus Capra_ibex Capra_sibirica Homo_sapiens Mus_musculus Ochotona_curzoniae Orcinus_orca Ovis_aries Rangifer_tarandus Rattus_norvegicus Sus_scrofa"
EXCLUDE="Conger_conger Gobiusculus_flavescens Melanogrammus_aeglefinus Corynebacterium_occultum Kroppenstedtia_eburnea Rhodococcus_globerulus Williamsia_herbipolensis"  # poissons/bacteries
###################################
# conda activate <env avec fastp flash2/flash seqkit bbmap bwa samtools python3>

mkdir -p $OUT/{flash,merged,dedup,reads,hits}; cd $OUT

# ---- 0. Liste des genomes -> genomes.tsv (nom, fasta, groupe)
: > genomes.tsv
for d in $GENOMES_DIR/*/; do
  sp=$(basename $d)
  [[ " $EXCLUDE " == *" $sp "* ]] && continue
  fa=$(ls $d/*.fna $d/*.fa $d/*.fasta 2>/dev/null | grep -v '\.fai$' | head -1 || true)
  [ -z "$fa" ] && { echo "pas de fasta: $sp" >&2; continue; }
  grp=plant; [[ " $MAMMALS " == *" $sp "* ]] && grp=mammal
  echo -e "$sp\t$fa\t$grp" >> genomes.tsv
done
for g in "${EXTRA_GENOMES[@]}"; do IFS='|' read n p c <<< "$g"; echo -e "$n\t$p\t$c" >> genomes.tsv; done
# index bwa si absent
while IFS=$'\t' read sp fa grp; do
  [ -f "$fa.bwt" ] || { echo "indexation $sp"; bwa index "$fa"; }
done < genomes.tsv

[ -s genomes.tsv ] || { echo "genomes.tsv vide" >&2; exit 1; }
wc -l genomes.tsv

# ---- 1. Pretraitement par echantillon
for S in $SAMPLES; do
  [ -s reads/$S.fa ] && continue
  P=$FASTP_DIR/clean_${S}_grouped_dedup_fastp

  # FLASH sur les paires non fusionnées par fastp
  flash ${P}_unmerged_R1.fastq.gz ${P}_unmerged_R2.fastq.gz \
        -m 10 -t $THREADS -d flash -o $S

  # reads fusionnes par fastp + reads fusionnes par FLASH
  cat ${P}_merged.fastq.gz > merged/$S.fastq.gz
  cat flash/$S.extendedFrags.fastq | gzip >> merged/$S.fastq.gz

  # seqkit rmdup, renommage court, longueurs
  seqkit rmdup merged/$S.fastq.gz -o dedup/$S.fastq
  seqkit replace -p '.+' -r "${S}_{nr}" dedup/$S.fastq -o dedup/$S.ren.fastq
  seqkit fx2tab -n -l dedup/$S.ren.fastq > reads/$S.lengths.tsv

  # bbduk (entropie), filtre longueur >= 50 pb, conversion en fasta (seqtk)
  bbduk.sh in=dedup/$S.ren.fastq out=dedup/$S.hc.fastq \
           entropy=0.9 entropywindow=50 entropyk=5
  seqkit seq -m $MIN_LEN dedup/$S.hc.fastq | seqtk seq -a - > reads/$S.fa
done

# ---- 2. Mapping par genome + extraction des hits filtres
# colonnes: read  espece  groupe  AS  identite  couverture
for S in $SAMPLES; do
  : > hits/$S.hits.tsv
  while IFS=$'\t' read sp fa grp; do
    bwa mem -t $THREADS -k 19 -T 25 "$fa" reads/$S.fa 2>/dev/null \
    | samtools view -F 2308 - \
    | awk -v sp=$sp -v g=$grp -v mid=$MIN_ID -v mcov=$MIN_COV 'BEGIN{OFS="\t"}
      { cig=$6; m=0;i=0;d=0;s=0; c=cig
        while (match(c,/^[0-9]+[MIDNSHP=X]/)) { n=substr(c,1,RLENGTH-1)+0; o=substr(c,RLENGTH,1); c=substr(c,RLENGTH+1)
          if(o=="M"||o=="="||o=="X")m+=n; else if(o=="I")i+=n; else if(o=="D")d+=n; else if(o=="S"||o=="H")s+=n }
        nm=0; as=0
        for(k=12;k<=NF;k++){ if($k ~ /^NM:i:/) nm=substr($k,6)+0; if($k ~ /^AS:i:/) as=substr($k,6)+0 }
        rl=m+i+s; al=m+i+d; id=100*(al-nm)/al; cov=100*(m+i)/rl
        if(id>=mid && cov>=mcov) print $1,sp,g,as,id,cov }' >> hits/$S.hits.tsv
  done < genomes.tsv
done

# ---- 3. Attribution + tables
cat > summarize.py <<'EOF'
import sys, collections, itertools
S=sys.argv[1]
best={}   # (scope, read) -> (key, {species})
by=collections.defaultdict(dict)
for l in open(f"hits/{S}.hits.tsv"):
    r,sp,g,a,i,c=l.rstrip("\n").split("\t"); a=int(a); i=float(i)
    for scope in ("all", "plants" if g=="plant" else "mammals"):
        d=by[scope].setdefault(r,{})
        if sp not in d or (a,i)>d[sp]: d[sp]=(a,i)
tot=sum(1 for _ in open(f"reads/{S}.fa") if _.startswith(">"))
with open(f"{S}.summary.tsv","w") as sm, open(f"{S}.species_counts.tsv","w") as sc, \
     open(f"{S}.read_assignments.tsv","w") as ra, open(f"{S}.shared_pairs.tsv","w") as pp:
    sm.write("scope\treads_total\treads_mapped\tunique_reads\tmultimap_reads\tpct_multimap\n")
    sc.write("scope\tspecies\treads_specific\treads_in_multimap\treads_total_hits\n")
    ra.write("scope\tread\tstatus\tspecies_set\tAS\tidentity\n")
    pp.write("scope\tspecies_A\tspecies_B\tshared_reads\n")
    for scope,reads in by.items():
        uniq=collections.Counter(); multi=collections.Counter(); pairs=collections.Counter(); nu=nm=0
        for r,d in reads.items():
            top=max((v[0],round(v[1],1)) for v in d.values())
            sps=sorted(s for s,v in d.items() if (v[0],round(v[1],1))==top)
            st="unique" if len(sps)==1 else "multimap"
            ra.write(f"{scope}\t{r}\t{st}\t{'|'.join(sps)}\t{top[0]}\t{top[1]}\n")
            if st=="unique": nu+=1; uniq[sps[0]]+=1
            else:
                nm+=1
                for s in sps: multi[s]+=1
                for a,b in itertools.combinations(sps,2): pairs[(a,b)]+=1
        n=nu+nm
        sm.write(f"{scope}\t{tot}\t{n}\t{nu}\t{nm}\t{100*nm/max(n,1):.2f}\n")
        for s in sorted(set(uniq)|set(multi)):
            sc.write(f"{scope}\t{s}\t{uniq[s]}\t{multi[s]}\t{uniq[s]+multi[s]}\n")
        for (a,b),v in pairs.most_common(): pp.write(f"{scope}\t{a}\t{b}\t{v}\n")
EOF
for S in $SAMPLES; do python3 summarize.py $S; done
echo "Termine: *.summary.tsv *.species_counts.tsv *.shared_pairs.tsv *.read_assignments.tsv"
