#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Documentation-only helper: where to get the reference databases ampliconflow
# expects. The pipeline never downloads anything itself -- you decide which
# release you use and pin it, which is what makes runs reproducible.
#
# Default paths (nextflow.config):
#   assets/databases/silva_nr99_v138.2_toGenus_trainset.fa.gz   (--ref_fasta_16s)
#   assets/databases/silva_v138.2_assignSpecies.fa.gz           (--ref_addspecies_16s)
#   assets/databases/unite_dynamic_all_dada2.fa.gz              (--ref_fasta_its)
# Any other location works: pass the paths explicitly.
# ---------------------------------------------------------------------------
set -euo pipefail
DEST="${1:-assets/databases}"

echo ">> 16S: SILVA 138.2 NR99, DADA2-formatted (Zenodo, 'DADA2 formatted 16S rRNA"
echo "   gene sequences for both bacteria & archaea', record 14169026)"
echo "   files: silva_nr99_v138.2_toGenus_trainset.fa.gz  silva_v138.2_assignSpecies.fa.gz"
echo
echo ">> 16S (alternatives): GTDB SSU (DADA2-formatted builds on Zenodo) or Greengenes2"
echo "   GTDB:        https://gtdb.ecogenomic.org/downloads"
echo "   Greengenes2: https://greengenes2.ucsd.edu/"
echo
echo ">> ITS: UNITE general FASTA release, dynamic, 'all eukaryotes' (works with DADA2)"
echo "   https://unite.ut.ee/repository.php  -> save as $DEST/unite_dynamic_all_dada2.fa.gz"
echo
echo ">> --tax_method sintax needs SINTAX-formatted headers ('>ID;tax=d:...,p:...'), e.g. the"
echo "   UNITE 'USEARCH/UTAX' release or the SILVA/RDP SINTAX builds on drive5.com"
echo
echo "Then run, e.g.:"
echo "  nextflow run . -profile docker --input samplesheet.csv \\"
echo "      --ref_fasta_16s $DEST/silva_nr99_v138.2_toGenus_trainset.fa.gz \\"
echo "      --ref_addspecies_16s $DEST/silva_v138.2_assignSpecies.fa.gz"
