#!/usr/bin/env bash
#
# Build transcripts.bed, the transcript spans ../bgs_annoPipeLine_python.py reads
# to label variants "Intronic": inside a transcript but outside the coding
# sequence, so UTRs are included. The coding sequence comes from stdpopsim.
#
# Requires: wget, gff2bed (BEDOPS).

set -euo pipefail

# Ensembl release 104, the release stdpopsim's DroMel annotations are built from.
gff3=Drosophila_melanogaster.BDGP6.32.104.chr.gff3
wget -nc http://ftp.ensembl.org/pub/release-104/gff3/drosophila_melanogaster/$gff3.gz
gunzip -kdf $gff3.gz

grep -P "\tmRNA\t|\ttranscript\t" $gff3 > transcripts.gff3
gff2bed < transcripts.gff3 > transcripts.bed
