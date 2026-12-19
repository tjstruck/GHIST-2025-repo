#!/usr/bin/env bash
#
# Build the annotation BEDs used by ../bgs_annoPipeLine_python.py to classify
# variants as nonsynonymous, synonymous, intronic, or intergenic.
#
# Outputs
#   cds.bed          coding sequence
#   exons.bed        exons (CDS + UTRs)
#   transcripts.bed  whole mRNA/transcript spans  <- the one the pipeline reads
#   utrs.bed         exons minus CDS, i.e. 5' and 3' UTRs
#   introns.bed      transcripts minus exons
#
# Introns are transcripts minus *exons*, not transcripts minus CDS. Subtracting
# CDS would leave the UTRs behind, so UTR variants would be labelled intronic.
# Since exons = CDS + UTRs, subtracting exons removes both and leaves only the
# intervening intronic sequence.
#
# Requires: wget, gffread, gff2bed (BEDOPS), bedtools.

set -euo pipefail

# Ensembl release 104 annotations. The stdpopsim DroMel catalog is built from the
# same release: FlyBase_BDGP6.32.51_CDS and FlyBase_BDGP6.32.51_exons.
wget -nc http://ftp.ensembl.org/pub/release-104/gff3/drosophila_melanogaster/Drosophila_melanogaster.BDGP6.32.104.chr.gff3.gz

# The interval tarballs stdpopsim itself distributes, kept for reference so the
# BEDs below can be checked against what stdpopsim uses.
wget -nc https://stdpopsim.s3-us-west-2.amazonaws.com/annotations/DroMel/FlyBase_BDGP6.32.51_CDS_v1.tar.gz
wget -nc https://stdpopsim.s3-us-west-2.amazonaws.com/annotations/DroMel/FlyBase_BDGP6.32.51_exons_v1.tar.gz
tar -xzf FlyBase_BDGP6.32.51_CDS_v1.tar.gz
tar -xzf FlyBase_BDGP6.32.51_exons_v1.tar.gz

gunzip -kdf Drosophila_melanogaster.BDGP6.32.104.chr.gff3.gz

# micromamba install bioconda::gffread bioconda::bedops bioconda::bedtools

# Coding sequence.
grep -P "\tCDS\t" Drosophila_melanogaster.BDGP6.32.104.chr.gff3 > DroMel.cds.gff3
gffread DroMel.cds.gff3 -T -o cds.gtf
gff2bed < cds.gtf > cds.bed

# Exons, which are CDS plus UTRs.
grep -P "\texon\t" Drosophila_melanogaster.BDGP6.32.104.chr.gff3 > DroMel.exons.gff3
gffread DroMel.exons.gff3 -T -o exons.gtf
gff2bed < exons.gtf > exons.bed

# Whole transcript spans.
grep -P "\tmRNA\t|\ttranscript\t" Drosophila_melanogaster.BDGP6.32.104.chr.gff3 > transcripts.gff3
gff2bed < transcripts.gff3 > transcripts.bed

# UTRs: exonic sequence that is not coding.
bedtools subtract -a exons.bed -b cds.bed > utrs.bed

# Introns: transcribed sequence that is not exonic.
bedtools subtract -a transcripts.bed -b exons.bed > introns.bed
