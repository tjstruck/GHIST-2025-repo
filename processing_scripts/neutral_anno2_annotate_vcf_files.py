import os

challenges = ["GHIST_2025_bottleneck", "GHIST_2025_secondary_contact", "GHIST_2025_admixture"]
# AA header lines exactly as in the released VCFs, unclosed quote included.
# Secondary contact was released with the longer description.
aa_header = {
    "GHIST_2025_bottleneck": '##INFO=<ID=AA,Number=1,Type=String,Description="Ancestral Allele. Format: AA. AA: Ancestral allele\n',
    "GHIST_2025_admixture": '##INFO=<ID=AA,Number=1,Type=String,Description="Ancestral Allele. Format: AA. AA: Ancestral allele\n',
    "GHIST_2025_secondary_contact": '##INFO=<ID=AA,Number=1,Type=String,Description="Ancestral Allele. Format: AA|REF|ALT|IndelType. AA: Ancestral allele, REF:Reference Allele, ALT:Alternate Allele, IndelType:Type of Indel (REF, ALT and IndelType are only defined for indels)\n',
}
for chal in challenges:
    for chaltype in ["final", "testing"]:
        fi = open(f"{chal}/{chal}.{chaltype}.reheader.vcf").readlines()
        fi_aa = open(f"{chal}/{chal}.{chaltype}.vcf",'w')
        for line in fi:
            if line.startswith("##"):
                fi_aa.write(line)
            elif line.startswith("#CHROM"):
                fi_aa.write(aa_header[chal])
                fi_aa.write(line)
            else:
                fi_aa.write(f"{'\t'.join(line.split('\t')[:7])}\tAA={line.split("\t")[3]}\t{'\t'.join(line.split('\t')[8:])}")
        fi_aa.close()
        os.system(f"bgzip -c {chal}/{chal}.{chaltype}.vcf > {chal}/{chal}.{chaltype}.vcf.gz")
        os.system(f"bcftools index {chal}/{chal}.{chaltype}.vcf.gz")
