# Stage 1, profiling: one sample's BAM to its zipstrain profile, then the check
# that it was made as the database's were, and the references it carries
# (presence.tsv). The settings come from bifido_typer.stages.profiling.

import shlex

from bifido_typer.stages.profiling import write_presence


# Its output is a folder, results/profile/<sample>/: status.tsv always, the two
# parquets only when there were reads to profile (the module's docstring).
rule zipstrain_profile:
    input:
        bam="results/bam/{sample}.bam",
        bai="results/bam/{sample}.bam.bai",
    output:
        folder=profile_output("results/profile/{sample}"),
    params:
        tmp="results/profile/{sample}.tmp",
        reference=f"--reference-fasta {shlex.quote(str(PROFILING.fasta))} "
        f"--stb-file {shlex.quote(str(PROFILING.stb))} "
        f"--bed-file {shlex.quote(str(PROFILING.bed))} "
        f"--genome-length-file {shlex.quote(str(PROFILING.genome_lengths))} "
        f"--null-model {shlex.quote(str(PROFILING.null_model))} "
        f"--profiling-contract {shlex.quote(str(PROFILING.contract))}",
        flags=shlex.join(PROFILING.flags),
    log:
        "results/logs/zipstrain_profile/{sample}.log",
    benchmark:
        "results/benchmarks/zipstrain_profile/{sample}.tsv"
    threads: 8
    conda:
        "../envs/zipstrain.yaml"
    # Built in a .tmp folder, renamed when complete: a killed job never leaves a
    # folder that looks finished, and a rerun starts from nothing.
    shell:
        """
        tmp={params.tmp:q}
        rm -rf "$tmp"
        mkdir -p "$tmp"
        version=$(zipstrain --version | sed -n 's/.*version //p')
        # From the index, so instant however large the BAM: only mapped reads
        # are in it (map's samtools view -F 4).
        reads=$(samtools idxstats {input.bam:q} | awk '{{n += $3}} END {{print n + 0}}')
        echo "zipstrain $version; $reads mapped reads" > {log:q}
        if [ "$reads" -eq 0 ]; then
            # zipstrain cannot profile an empty BAM (it fails and exits 0).
            outcome=no_reads_mapped
        else
            # A CSV, whatever zipstrain's help says (cli.py:1863).
            printf 'sample_name,bamfile\\n%s,%s\\n' {wildcards.sample} \
                "$PWD/{input.bam}" > "$tmp/input.csv"
            zipstrain profile --input-table "$tmp/input.csv" {params.reference} \
                {params.flags} --threads {threads} --run-dir "$tmp/zipstrain" \
                >> {log:q} 2>&1
            # zipstrain exits 0 and reports "completed" even when its batch
            # failed and wrote nothing (2.0.0, measured), so only the files
            # themselves show that it worked.
            for kind in profile genome_stats; do
                made="$tmp/zipstrain/{wildcards.sample}/{wildcards.sample}_$kind.parquet"
                if [ ! -s "$made" ]; then
                    echo "zipstrain wrote no $kind parquet, though it exited 0;" \
                        "its own logs are in $tmp/zipstrain" | tee -a {log:q} >&2
                    exit 1
                fi
                mv "$made" "$tmp/"
            done
            rm -rf "$tmp/zipstrain" "$tmp/input.csv"
            outcome=profiled
        fi
        printf 'key\\tvalue\\nsample\\t%s\\nzipstrain_version\\t%s\\nmapped_reads\\t%s\\noutcome\\t%s\\n' \
            {wildcards.sample} "$version" "$reads" "$outcome" > "$tmp/status.tsv"
        mv "$tmp" {output.folder:q}
        """


# Runs our own check, in the outer environment: no tools, a second or two, so
# not worth a cluster job of its own.
rule presence:
    input:
        folder="results/profile/{sample}",
    output:
        "results/typing/{sample}/presence.tsv",
    benchmark:
        "results/benchmarks/presence/{sample}.tsv"
    localrule: True
    run:
        write_presence(
            Path(input.folder), wildcards.sample, DB, MANIFEST, Path(output[0])
        )
