#!/bin/bash

# -----------------------------------------------------------------------------
# Prep DeepVariant gVCF files
# -----------------------------------------------------------------------------

## For female libraries, add ChrY contig line to gVCF.
## (Female libraries were aligned to a modified reference genome lacking a Y chromosome.)
for FILE in $(ls *female*.deepvariant.gvcf.gz)
do
	mv ${FILE} tmp.${FILE}
	## have to remove contig lines first, or bcftools reheader doesn't add them in the 
	## correct order
	gzip -cd tmp.${FILE} | grep -v "^##contig" > tmp.nocontigs.${FILE}.vcf
	bcftools reheader \
		-f ${REF_DIR}/Canis_lupus_var_CPS14009.HAP1.mainGenome.fasta.gz.fai \
		tmp.nocontigs.${FILE}.vcf | \
		bcftools view -O z -o ${FILE}
	rm tmp.${FILE}
	rm tmp.nocontigs.${FILE}.vcf
done

echo ">>> file copy + header update complete - " $(TZ=${ZONE} date) >> ${LOGFILE} 


# -----------------------------------------------------------------------------
# Merge calls
# -----------------------------------------------------------------------------

readonly GLNEXUS_IMAGE=docker://ghcr.io/dnanexus-rnd/glnexus:v1.4.1

ls ./*.gvcf.gz > tmp_gvcf.list
SAMP_CT=$(wc -l < tmp_gvcf.list)

apptainer exec ${GLNEXUS_IMAGE} \
	glnexus_cli \
		--config DeepVariantWGS \
		--trim-uncalled-alleles \
		--list tmp_gvcf.list \
		--threads 64 > \
		n${SAMP_CT}.jointcalls.bcf

bcftools view n${SAMP_CT}.jointcalls.bcf | \
	bgzip -@ 64 > \
	dog_n${SAMP_CT}.modref.DeepVariantgVCF_GLnexus.jointcalls.vcf.gz
	

# -----------------------------------------------------------------------------
# Filter calls
# -----------------------------------------------------------------------------

VCF="dog_n${SAMP_CT}.modref.DeepVariantgVCF_GLnexus.jointcalls.vcf.gz"
BASE=$(basename ${VCF} .vcf.gz)

## Frequency and quality filtering
bcftools view \
	-r Chr01,Chr02,Chr03,Chr04,Chr05,Chr06,Chr07,Chr08,Chr09,Chr10,Chr11,Chr12,Chr13,Chr14,Chr15,Chr16,Chr17,Chr18,Chr19,Chr20,Chr21,Chr22,Chr23,Chr24,Chr25,Chr26,Chr27,Chr28,Chr29,Chr30,Chr31,Chr32,Chr33,Chr34,Chr35,Chr36,Chr37,Chr38 \
	-i 'F_MISSING<=0.01' \
	-q 0.05:minor \
	-m 2 \
	-M 2 \
	--types snps \
	--trim-alt-alleles \
	--exclude-uncalled \
	-O z \
	-o ${BASE}.chromAuto.maf05.1percmiss.biSNPs.vcf.gz \
	${VCF}
		
bcftools filter \
	-i 'sMIN(FORMAT/GQ) >= 20' \
	-S . \
	-o ${BASE}.chromAuto.maf05.1percmiss.biSNPs.GQ20.vcf.gz \
	-O z \
	${BASE}.chromAuto.maf05.1percmiss.biSNPs.vcf.gz

## HWE filtering
plink \
	--vcf ${BASE}.chromAuto.maf05.1percmiss.biSNPs.GQ20.vcf.gz \
	--hwe 1e-4 \
	--allow-extra-chr \
	--dog \
	--vcf-half-call missing \
	--write-snplist \
    --out phased-hwe1e-4

bcftools view \
	-i 'ID=@phased-hwe1e-4.snplist' \
	-O z \
	-o ${BASE}.chromAuto.maf05.1percmiss.biSNPs.GQ20.hwe1e-4.vcf.gz \
	${BASE}.chromAuto.maf05.1percmiss.biSNPs.GQ20.vcf.gz

## LD pruning
VCF="${BASE}.chromAuto.maf05.1percmiss.biSNPs.GQ20.hwe1e-4.vcf.gz"
BASE=$(basename ${VCF} .vcf.gz)
THRESH=0.6

plink \
	--vcf ${VCF} \
	--double-id \
	--allow-extra-chr \
	--dog \
	--vcf-half-call missing \
	--set-missing-var-ids @:# \
	--indep-pairwise 50 5 ${THRESH} \
	--out ${BASE}.r2_${THRESH}.ldprun

bcftools view \
	--include ID==@${BASE}.r2_${THRESH}.ldprun.prune.in \
	-o ${BASE}.r2_${THRESH}.ldprun.vcf.gz \
	-O z \
	${VCF}

# -----------------------------------------------------------------------------
# Downsample
# -----------------------------------------------------------------------------

VCF="${BASE}.r2_${THRESH}.ldprun.vcf.gz"
BASE=$(basename ${VCF} .vcf.gz)

for N_SNPS in 5e3 10e3 50e3 100e3
do
	OUT_VCF="${BASE}-${N_SNPS}.vcf.gz"
	plink \
		--vcf ${VCF} \
		--thin-count ${N_SNPS} \
		--allow-extra-chr \
		--dog \
		--vcf-half-call missing \
		--recode vcf \
		--out ${OUT_VCF}
done

# -----------------------------------------------------------------------------
# Call ROHs
# -----------------------------------------------------------------------------

PLINK_IN="${BASE}-plink"

plink \
	--vcf ${VCF} \
	--vcf-half-call missing \
	--dog \
	--out ${PLINK_IN}

plink \
	--bim ${PLINK_IN}.bim \
	--bed ${PLINK_IN}.bed \
	--fam ${PLINK_IN}.fam \
	--dog \
	--homozyg \
	--homozyg-kb 100 \
	--out ${PLINK_IN}_roh_100kb_0het \
	--homozyg-window-het 0

# -----------------------------------------------------------------------------
# Calculate heterozygosity
# -----------------------------------------------------------------------------

for VCF in $(ls ${BASE}*.vcf.gz)
do
	SET=$(basename $VCF .vcf.gz)
	vcftools \
		--het \
		--gzvcf ${VCF} \
		--out ${SET}
done
