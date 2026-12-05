#!/usr/bin/env bash
# Rebuild the browser app and the offline kit from public NCBI, GTDB and UNITE data.
#
#   bash demo/build_all.sh <work-dir>
#
# Needs: python3 (numpy, pydivsufsort), node >= 18, curl, about 3 GB of free disk
# (the 1.9 GB of organelle genomes are streamed, not stored) and 30-60 minutes.
# Outputs in <work-dir>:
#   site/                         the web app (ampliconflow-demo.html + db*/ + ex*/ + vendor/) for any static host
#   kit/ampliconflow-local.zip    offline app (python app.py / start_windows.bat)
#   kit/dist/*.whl                pip package (command: ampliconflow)
# Downloads already present in <work-dir>/dl are reused.
set -euo pipefail
W=$(mkdir -p "$1" && cd "$1" && pwd)
HERE=$(cd "$(dirname "$0")" && pwd)
K="$HERE/kaiju16s"
DL="$W/dl"; mkdir -p "$DL"/{refseq16s,its,amr,org,genomes,gtdb,unite}
get() { [ -s "$2" ] || curl -sS --retry 4 --retry-delay 5 -o "$2" "$1"; }
NCBI=https://ftp.ncbi.nlm.nih.gov

echo ">> 1. downloads"
for f in bacteria.16SrRNA.fna.gz bacteria.16SrRNA.gbff.gz; do get "$NCBI/refseq/TargetedLoci/Bacteria/$f" "$DL/refseq16s/$f"; done
for f in archaea.16SrRNA.fna.gz archaea.16SrRNA.gbff.gz; do get "$NCBI/refseq/TargetedLoci/Archaea/$f" "$DL/refseq16s/$f"; done
get "$NCBI/pub/taxonomy/new_taxdump/new_taxdump.tar.gz" "$DL/refseq16s/new_taxdump.tar.gz"
[ -s "$DL/refseq16s/taxidlineage.dmp" ] || tar -xzf "$DL/refseq16s/new_taxdump.tar.gz" -C "$DL/refseq16s" rankedlineage.dmp nodes.dmp taxidlineage.dmp
[ -s "$DL/refseq16s/download_date.txt" ] || date -u +%F > "$DL/refseq16s/download_date.txt"
for f in fungi.ITS.fna.gz fungi.ITS.gbff.gz; do get "$NCBI/refseq/TargetedLoci/Fungi/$f" "$DL/its/$f"; done
[ -s "$DL/its/download_date.txt" ] || date -u +%F > "$DL/its/download_date.txt"
A="$NCBI/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest"
for f in AMR_CDS.fa ReferenceGeneCatalog.txt version.txt; do get "$A/$f" "$DL/amr/$f"; done
[ -s "$DL/amr/download_date.txt" ] || date -u +%F > "$DL/amr/download_date.txt"
for i in 1 2 3; do
  [ -s "$DL/org/plastid.$i.tsv" ] || curl -sS --retry 4 "$NCBI/refseq/release/plastid/plastid.$i.genomic.gbff.gz" | python3 "$K/extract_organelle_rrna.py" chloroplast > "$DL/org/plastid.$i.tsv"
done
[ -s "$DL/org/mito.1.tsv" ] || curl -sS --retry 4 "$NCBI/refseq/release/mitochondrion/mitochondrion.1.genomic.gbff.gz" | python3 "$K/extract_organelle_rrna.py" mitochondria > "$DL/org/mito.1.tsv"
for a in 000/240/185/GCF_000240185.1_ASM24018v2 000/005/845/GCF_000005845.2_ASM584v2 000/007/785/GCF_000007785.1_ASM778v1 \
         000/013/425/GCF_000013425.1_ASM1342v1 000/021/145/GCF_000021145.1_ASM2114v1 000/009/045/GCF_000009045.1_ASM904v1 000/069/965/GCF_000069965.1_ASM6996v1; do
  n=$(basename "$a"); get "$NCBI/genomes/all/GCF/$a/${n}_genomic.fna.gz" "$DL/genomes/${n}_genomic.fna.gz"
done

# wider references: GTDB species-representative 16S (CC BY-SA 4.0) and the UNITE general FASTA release (CC BY 4.0)
GT=https://data.gtdb.ecogenomic.org/releases/latest
for f in bac120_ssu_reps.fna.gz ar53_ssu_reps.fna.gz; do get "$GT/genomic_files_reps/$f" "$DL/gtdb/$f"; done
get "$GT/VERSION.txt" "$DL/gtdb/VERSION.txt"
[ -s "$DL/gtdb/download_date.txt" ] || date -u +%F > "$DL/gtdb/download_date.txt"
UNITE_DOI=${UNITE_DOI:-10.15156/BIO/3671841}      # UNITE general FASTA release for Fungi (version 20.11.2026)
if ! ls "$DL"/unite/sh_general_release_dynamic_*.fasta > /dev/null 2>&1; then
  U=$(curl -sS "https://api.plutof.ut.ee/v1/public/dois/?format=vnd.api%2Bjson&identifier=$UNITE_DOI" | python3 -c 'import json,sys; print(json.load(sys.stdin)["data"][0]["attributes"]["media"][0]["url"])')
  get "$U" "$DL/unite/unite.tgz" && tar -xzf "$DL/unite/unite.tgz" -C "$DL/unite" --no-same-owner
fi
[ -s "$DL/unite/download_date.txt" ] || date -u +%F > "$DL/unite/download_date.txt"

echo ">> 2. indexes"
S="$W/site"; mkdir -p "$S"
python3 "$K/build_index.py" "$DL/refseq16s" "$S/db" --organelles="$DL/org"
python3 "$K/build_index.py" "$DL/its" "$S/db_its" --loci=fungi.ITS --taxdump="$DL/refseq16s" --top=kingdom --marker=ITS \
        --min-len=300 --cutoffs=0,0.75,0.809,0.812,0.885,0.943,0.995 \
        --note="class..genus: Vu et al. 2019; species raised to 99.5% after a leave-out test (wrong species for unknown species 15% -> 2.7%)"
python3 "$K/prepare_amr.py" "$DL/amr" "$W/amrprep"
python3 "$K/build_index.py" - "$S/db_amr" --custom="$W/amrprep/amr.fna.gz:$W/amrprep/amr_lineages.tsv" --marker=AMR \
        --ranks=type,class,subclass,gene_family,allele,-,- --cutoffs=0.9,0.9,0.9,0.9,0.99,2,2 --min-len=150 \
        --source="NCBI AMRFinderPlus Reference Gene Catalog $(cat "$DL/amr/version.txt"), acquired resistance genes"

# GTDB: drop 16S genes from contaminating contigs (checked against the NCBI type-strain index), then index
python3 "$K/prepare_gtdb.py" "$DL/gtdb/bac120_ssu_reps.fna.gz" "$DL/gtdb/ar53_ssu_reps.fna.gz" "$W/gtdbprep"
node "$K/gtdb_screen.js" "$S/db/" "$W/gtdbprep/gtdb_ssu.fna.gz" "$W/gtdbprep/gtdb_ssu_lineages.tsv" "$W/gtdbprep/screen.tsv"
python3 "$K/screen_gtdb.py" "$W/gtdbprep/gtdb_ssu_lineages.tsv" "$W/gtdbprep/screen.tsv" "$W/gtdbprep/contaminant_ssu.tsv"
python3 "$K/prepare_gtdb.py" "$DL/gtdb/bac120_ssu_reps.fna.gz" "$DL/gtdb/ar53_ssu_reps.fna.gz" "$W/gtdbprep" --exclude="$W/gtdbprep/contaminant_ssu.tsv"
cp "$DL/gtdb/download_date.txt" "$W/gtdbprep/"
python3 "$K/build_index.py" "$DL/refseq16s" "$S/db_gtdb" --custom="$W/gtdbprep/gtdb_ssu.fna.gz:$W/gtdbprep/gtdb_ssu_lineages.tsv" --organelles="$DL/org" --min-len=1000 \
        --source="GTDB release $(head -1 "$DL/gtdb/VERSION.txt" | tr -d 'v ') species-representative 16S rRNA genes (Bacteria + Archaea, at least 1,000 bases; contaminant genes removed) with GTDB taxonomy"
python3 "$K/prepare_unite.py" "$(ls "$DL"/unite/sh_general_release_dynamic_*.fasta | grep -v _dev | head -1)" "$W/uniteprep"
cp "$DL/unite/download_date.txt" "$W/uniteprep/"
python3 "$K/build_index.py" - "$S/db_unite" --custom="$W/uniteprep/unite_its.fna.gz:$W/uniteprep/unite_its_lineages.tsv" --top=kingdom --marker=ITS \
        --min-len=300 --cutoffs=0,0.75,0.809,0.812,0.885,0.943,0.995 --source="UNITE general FASTA release for Fungi (doi:$UNITE_DOI), one sequence per species hypothesis, with UNITE taxonomy"

echo ">> 2b. Bracken tables for the Kraken-style method (like bracken-build)"
node "$K/build_bracken.js" "$K/kaiju16s.js" "$S/db" 150,250,300,450,full
node "$K/build_bracken.js" "$K/kaiju16s.js" "$S/db_its" 150,250,300,full
node "$K/build_bracken.js" "$K/kaiju16s.js" "$S/db_gtdb" 150,250,300,450,full
node "$K/build_bracken.js" "$K/kaiju16s.js" "$S/db_unite" 150,250,300,full

echo ">> 3. example data"
node "$K/make_examples.js" "$K/kaiju16s.js" "$S/db" "$S/ex2" "$DL/org"
node "$K/make_its_examples.js" "$K/kaiju16s.js" "$S/db_its" "$S/ex_its"
node "$K/make_shotgun_examples.js" "$DL/genomes" "$W/shotgun" 25000
node "$K/make_shotgun_examples.js" "$DL/genomes" "$W/shotgun" 0 --hifi=1200
mkdir -p "$S/ex_shotgun/pacbio" && cp "$W"/shotgun/*.b64.txt "$S/ex_shotgun/" && cp "$W"/shotgun/pacbio/*.b64.txt "$S/ex_shotgun/pacbio/"

echo ">> 4. page"
B="$W/pagebuild"; mkdir -p "$B/site"
cp "$HERE/template.html" "$HERE/engine.js" "$B/"
python3 "$HERE/build.py" "$B"
AF_MODE=shotgun python3 "$HERE/build.py" "$B"
cp "$B/site/ampliconflow-demo.html" "$B/site/ampliconflow-shotgun.html" "$S/"
mkdir -p "$S/vendor"
if [ ! -s "$S/vendor/jszip.min.js" ]; then        # JSZip 3.10.1 (MIT): CDN, else the npm registry
  curl -sSf --retry 3 -o "$S/vendor/jszip.min.js" https://cdnjs.cloudflare.com/ajax/libs/jszip/3.10.1/jszip.min.js || {
    rm -f "$S/vendor/jszip.min.js"
    (cd "$W" && npm pack jszip@3.10.1 --silent > /dev/null && tar -xzf jszip-3.10.1.tgz package/dist/jszip.min.js)
    cp "$W/package/dist/jszip.min.js" "$S/vendor/jszip.min.js"
  }
fi

echo ">> 5. offline kits + pip package"
# the shotgun app first (its kit list goes to a separate site folder), then the full app (writes $S/kit)
SG="$W/site_shotgun"; mkdir -p "$SG"; cp "$S/ampliconflow-shotgun.html" "$SG/"
for d in db db_gtdb db_amr ex_shotgun vendor; do [ -e "$SG/$d" ] || ln -s "$S/$d" "$SG/$d"; done
python3 "$HERE/local/build_local.py" "$SG" "$S/vendor/jszip.min.js" "$W/kit" --page=ampliconflow-shotgun.html --data=db,db_gtdb,db_amr,ex_shotgun --name=ampliconflow-shotgun-local
python3 "$HERE/local/build_local.py" "$S" "$S/vendor/jszip.min.js" "$W/kit" --wheel
echo "done: $S (web app), $W/kit (offline zip + wheel)"
