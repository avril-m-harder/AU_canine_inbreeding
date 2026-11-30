#!/bin/bash

# -----------------------------------------------------------------------------
# Read alignment
# -----------------------------------------------------------------------------

## Align HiFi reads to reference.
pbmm2 align Canis_lupus_var_CPS14009.HAP1.mainGenome.fasta SAMPLE.ccs.bam.fofn SAMPLE.kinetics.bam --sort --preset CCS --sample SAMPLE --log-level INFO

## Filter BAM to remove kinetics tags and index.
samtools view --no-PG -x fi,fp,fn,ri,rp,rn -o SAMPLE.bam SAMPLE.kinetics.bam
samtools index SAMPLE.bam

## Produce QC files.
for x in $(cat chrs.newRef.dat | awk '{print $1}'); do samtools coverage -r $x SAMPLE.bam | tail -1 >> SAMPLE.coverage.dat; done
samtools depth -a SAMPLE.bam | awk '{{totseq +=1}if ($3>=20){totbases += 1}}END{print "********************""\n""Total Bases: "totseq"\n""Total Bases with Coverage >=20: "totbases"\n""Percentage of genome covered at 20x or greater: "(totbases/totseq)*100"\n""********************"}' >> SAMPLE.coverage.dat


# -----------------------------------------------------------------------------
# Variant calling
# -----------------------------------------------------------------------------

## Pull the image.
singularity pull docker://google/deepvariant:1.6.1

## Run DeepVariant.
singularity run -B /home/,/mnt/,/usr/lib/locale/:/usr/lib/locale/ \
        docker://google/deepvariant:1.6.1 \
        /opt/deepvariant/bin/run_deepvariant \
        --model_type=PACBIO \
        --ref=Canis_lupus_var_CPS14009.HAP1.mainGenome.fasta \
        --reads=SAMPLE.bam \
        --output_vcf=SAMPLE.deepvariant.vcf.gz \
        --output_gvcf=SAMPLE.deepvariant.gvcf.gz \
        --num_shards=62
