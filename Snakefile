SAMPLE = "SRR2584866"
REF = "data/ref.fna"
OUT = "snk_results"

wildcard_constraints:
    sample="SRR[0-9]+",
    r="[12]"

rule all:
    input:
        OUT + "/variants.vcf",
        OUT + "/flagstat.txt",
        expand(OUT + "/fastqc/{sample}_{r}_fastqc.html", sample=SAMPLE, r=[1, 2])

rule fastqc:
    input:
        "data/{sample}_{r}.fastq"
    output:
        OUT + "/fastqc/{sample}_{r}_fastqc.html"
    shell:
        "fastqc --outdir " + OUT + "/fastqc {input}"

rule bwa_index:
    input:
        REF
    output:
        multiext(REF, ".amb", ".ann", ".bwt", ".pac", ".sa")
    shell:
        "bwa index {input}"

rule align_sort:
    input:
        ref=REF,
        idx=multiext(REF, ".amb", ".ann", ".bwt", ".pac", ".sa"),
        r1="data/{sample}_1.fastq",
        r2="data/{sample}_2.fastq"
    output:
        OUT + "/{sample}.sorted.bam"
    threads: 4
    shell:
        "bwa mem -t {threads} {input.ref} {input.r1} {input.r2} | samtools sort -o {output} -"

rule index_bam:
    input:
        OUT + "/{sample}.sorted.bam"
    output:
        OUT + "/{sample}.sorted.bam.bai"
    shell:
        "samtools index {input}"

rule flagstat:
    input:
        bam=OUT + "/" + SAMPLE + ".sorted.bam",
        bai=OUT + "/" + SAMPLE + ".sorted.bam.bai"
    output:
        OUT + "/flagstat.txt"
    shell:
        "samtools flagstat {input.bam} > {output}"

rule call_variants:
    input:
        ref=REF,
        bam=OUT + "/" + SAMPLE + ".sorted.bam",
        bai=OUT + "/" + SAMPLE + ".sorted.bam.bai"
    output:
        OUT + "/variants_raw.vcf"
    shell:
        "bcftools mpileup -Ou -f {input.ref} {input.bam} | "
        "bcftools call -mv --ploidy 1 -Ov -o {output}"

rule filter_variants:
    input:
        OUT + "/variants_raw.vcf"
    output:
        OUT + "/variants.vcf"
    shell:
        "bcftools filter -i 'QUAL>=30 && DP>=10' -o {output} {input}"
