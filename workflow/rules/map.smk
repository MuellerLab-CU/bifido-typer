# Stage 1, mapping: one sample's reads to one sorted, indexed BAM of the reads
# that mapped. The arguments come from bifido_typer.stages.mapping.

import shlex

from bifido_typer.stages.mapping import bowtie2_reads


rule map:
    input:
        reads=lambda wc: [*SAMPLES[wc.sample].fastq_1, *SAMPLES[wc.sample].fastq_2],
    output:
        bam=bam_output("results/bam/{sample}.bam"),
        bai=bam_output("results/bam/{sample}.bam.bai"),
    params:
        index=str(MAPPING.index),
        reads=lambda wc: shlex.join(bowtie2_reads(SAMPLES[wc.sample])),
        quality=QUALITY,
        view=shlex.join(MAPPING.view_flags),
    log:
        "results/logs/map/{sample}.log",
    # Time, peak memory and IO of each job: what mem_mb and runtime are set from.
    benchmark:
        "results/benchmarks/map/{sample}.tsv"
    threads: 8
    conda:
        "../envs/zipstrain.yaml"
    # Versions are recorded, not checked: the environment pins them. Written to
    # .tmp names and renamed only after samtools quickcheck, so a killed job
    # never leaves a BAM that looks finished. The index is renamed first: a BAM
    # without its index is plainly unfinished, one with a stale index is not.
    shell:
        """
        # The first line of each --version is the version. sed, not head: head
        # stops reading early, and under pipefail the writer's SIGPIPE fails the job.
        {{ bowtie2 --version | sed -n 1p; samtools --version | sed -n 1p; }} > {log:q}
        tmp={output.bam:q}.tmp
        # Clear what a killed attempt left. Not tidiness: samtools sort skips
        # chunk names that already exist and then merges the wrong chunks,
        # exiting 0 with reads missing and a BAM that passes quickcheck
        # (measured: 393,028 records in, 392,994 out). -T fixes the chunks'
        # names so that they can be found here.
        rm -f "$tmp" {output.bai:q}.tmp "$tmp".sort.*.bam
        bowtie2 -x {params.index:q} {params.reads} {params.quality} \
            --threads {threads} 2>> {log:q} \
          | samtools view -b {params.view} - 2>> {log:q} \
          | samtools sort -@ 2 -T "$tmp".sort -O bam -o "$tmp" - 2>> {log:q}
        samtools quickcheck "$tmp"
        samtools index -o {output.bai:q}.tmp "$tmp"
        mv {output.bai:q}.tmp {output.bai:q}
        mv "$tmp" {output.bam:q}
        """
