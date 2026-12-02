# Stage 2, comparison: each species group's samples against its members. Two
# routes, chosen per group by the database, and run side by side:
#
#   compare_store  groups with a store (19 in v1.0.2): zipstrain's three steps on
#                  a private copy of the store, as the pilot did
#                  (legacy/scripts/type_group.py)
#   compare_table  groups without one (6, each a single genome): zipstrain
#                  compare --method table against a copy of the member's profile
#
# then rule comparisons, our check of either. The settings and the checks are in
# bifido_typer.stages.comparing; where the work happens, in
# scripts/compare_workdir.sh.
#
# NOTHING FROM THE DATABASE IS GIVEN TO ZIPSTRAIN, only plain copies (no link,
# no clone). append-matrix-db rewrites matrix_db.h5 in place and matrix-compare
# rewrites matrix_compare.duckdb in place (measured 2026-12-02: same inode, new
# content), so a link would write into the database. The table route only reads
# its profiles (measured), and is given copies all the same, by decision.

from bifido_typer.stages.comparing import (
    group_samples,
    groups_to_compare,
    member_profiles,
    store_files,
    write_comparisons,
    zipstrain_memory_gb,
)

STORE_GROUPS = "|".join(re.escape(g.group_id) for g in GROUPS if g.has_store)
TABLE_GROUPS = "|".join(re.escape(g.group_id) for g in GROUPS if not g.has_store)


def planned_samples(wildcards):
    """The group's samples, from the plan: known once group_plan has run."""
    return group_samples(
        Path(checkpoints.group_plan.get().output[0]), wildcards.group
    )


def sample_profiles(wildcards):
    # The samples' own profiles, not the plan: the plan is rewritten whenever
    # any sample changes, and a group must be redone only when its own did.
    return [f"results/profile/{s}" for s in planned_samples(wildcards)]


def compared_groups(wildcards):
    plan = Path(checkpoints.group_plan.get().output[0])
    groups = groups_to_compare(plan, has_store=True)
    groups += groups_to_compare(plan, has_store=False)
    return [f"results/compare/{group}/comparisons.parquet" for group in groups]


rule compare_store:
    input:
        profiles=sample_profiles,
        store=lambda wc: [str(p) for p in store_files(DB, GROUP_BY_ID[wc.group])],
    output:
        export=temp("results/compare/{group}/export.parquet"),
        stored="results/compare/{group}/stored_samples.txt",
        # The samples this run was given, for rule comparisons: it cannot read
        # the plan itself without being redone whenever any sample changes.
        planned="results/compare/{group}/planned_samples.txt",
        status="results/compare/{group}/compare_status.tsv",
    params:
        # A parameter, so that a group whose sample list changed is redone.
        samples=lambda wc: " ".join(planned_samples(wc)),
        scope=lambda wc: GROUP_BY_ID[wc.group].reference,
        ani=COMPARE.ani_method,
        calculate=COMPARE.calculate,
        kernel=COMPARE.compare_kernel,
        database=str(DB.root),
        # zipstrain's own budget, below the job's memory.
        memory_gb=lambda wc, resources: zipstrain_memory_gb(
            getattr(resources, "mem_mb", None)
        ),
    log:
        "results/logs/compare_store/{group}.log",
    benchmark:
        "results/benchmarks/compare_store/{group}.tsv"
    threads: 4
    wildcard_constraints:
        group=STORE_GROUPS,
    conda:
        "../envs/zipstrain.yaml"
    # compare_workdir is read here, not passed as a parameter: where the work
    # happens must never make Snakemake redo a group. Quoted by hand, not :q,
    # which turns an empty value into no argument at all; workdir_setting
    # allows no quote, $ or backtick inside it.
    shell:
        """
        exec > {log:q} 2>&1
        source "{workflow.basedir}/scripts/compare_workdir.sh"
        # numpy's BLAS otherwise starts one thread per core of the node.
        export OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS={threads} MKL_NUM_THREADS={threads}

        # Room for the copied store and what zipstrain adds to it.
        need_kb=$(( ( $(wc -c < {input.store[0]:q}) + $(wc -c < {input.store[1]:q}) ) * 3 / 2 / 1024 ))
        make_workdir {wildcards.group} "{COMPARE_WORKDIR[0]}" "{COMPARE_WORKDIR[1]}" \
            {params.database:q} "$need_kb"
        before=$(file_state {input.store[0]:q} {input.store[1]:q})

        SECONDS=0
        copy_checked {input.store[0]:q} "$work/matrix_db.h5"
        copy_checked {input.store[1]:q} "$work/matrix_compare.duckdb"
        copy_s=$SECONDS

        # The samples by name: zipstrain takes the name from the link's. These
        # are our own profiles, which it only reads.
        mkdir "$work/new_profiles"
        for s in {params.samples}; do
            ln -s "$PWD/results/profile/$s/${{s}}_profile.parquet" "$work/new_profiles/$s.parquet"
        done

        SECONDS=0
        zipstrain utilities append-matrix-db -p "$work/new_profiles" \
            -m "$work/matrix_db.h5" --memory-limit-gb {params.memory_gb}
        append_s=$SECONDS
        # On the COPIED compare database: its member pairs are marked done, so
        # only the samples' pairs are computed.
        SECONDS=0
        zipstrain utilities matrix-compare -m "$work/matrix_db.h5" \
            -o "$work/matrix_compare.duckdb" -g {params.scope} -a {params.ani} \
            --calculate {params.calculate} --compare-kernel {params.kernel} \
            --backend numpy --memory-limit-gb {params.memory_gb}
        compare_s=$SECONDS
        zipstrain utilities matrix-compare-export -m "$work/matrix_compare.duckdb" \
            -o "$work/export.parquet"
        # Exists: what is in it is checked by rule comparisons.
        if [ ! -f "$work/export.parquet" ]; then
            echo "zipstrain wrote no export, though it exited 0" >&2; exit 1
        fi

        # The store's own list of samples, before the copy is deleted: it tells
        # a sample with nothing to compare from one that was never appended.
        python -c 'import sys, duckdb; print("\\n".join(n for (n,) in duckdb.connect(sys.argv[1], read_only=True).execute("SELECT sample_name FROM matrix_compare_samples ORDER BY sample_name").fetchall()))' \
            "$work/matrix_compare.duckdb" > {output.stored:q}.tmp
        mv {output.stored:q}.tmp {output.stored:q}
        printf '%s\\n' {params.samples} > {output.planned:q}
        mv "$work/export.parquet" {output.export:q}

        if [ "$(file_state {input.store[0]:q} {input.store[1]:q})" != "$before" ]; then
            echo "THE SHIPPED STORE CHANGED during this job: $before" >&2
            exit 1
        fi
        printf 'key\\tvalue\\nroute\\tstore\\nzipstrain_version\\t%s\\nsamples\\t%s\\ncopy_seconds\\t%s\\nappend_seconds\\t%s\\ncompare_seconds\\t%s\\n' \
            "$(zipstrain --version | sed -n 's/.*version //p')" \
            "$(echo {params.samples} | wc -w | tr -d ' ')" "$copy_s" "$append_s" "$compare_s" \
            > {output.status:q}
        """


rule compare_table:
    input:
        profiles=sample_profiles,
        members=lambda wc: [
            str(path) for _, path in member_profiles(DB, GROUP_BY_ID[wc.group])
        ],
    output:
        export=temp("results/compare/{group}/export.parquet"),
        stored="results/compare/{group}/stored_samples.txt",
        planned="results/compare/{group}/planned_samples.txt",
        status="results/compare/{group}/compare_status.tsv",
    params:
        samples=lambda wc: " ".join(planned_samples(wc)),
        members=lambda wc: " ".join(
            name for name, _ in member_profiles(DB, GROUP_BY_ID[wc.group])
        ),
        ani=COMPARE.ani_method,
        calculate=COMPARE.calculate,
        min_cov=COMPARE.min_cov,
        database=str(DB.root),
    log:
        "results/logs/compare_table/{group}.log",
    benchmark:
        "results/benchmarks/compare_table/{group}.tsv"
    threads: 2
    wildcard_constraints:
        group=TABLE_GROUPS,
    conda:
        "../envs/zipstrain.yaml"
    # No store protects the settings on this route, so every one is passed from
    # the manifest. Never --allow-mismatch: it turns off zipstrain's check that
    # all the profiles carry the same hashes.
    shell:
        """
        exec > {log:q} 2>&1
        source "{workflow.basedir}/scripts/compare_workdir.sh"
        export OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS={threads} MKL_NUM_THREADS={threads}

        need_kb=$(( $(cat {input.members:q} | wc -c) * 3 / 1024 + 1024 ))
        make_workdir {wildcards.group} "{COMPARE_WORKDIR[0]}" "{COMPARE_WORKDIR[1]}" \
            {params.database:q} "$need_kb"
        before=$(file_state {input.members:q})

        # The table: the members' copies, then the samples' own profiles.
        mkdir "$work/members"
        echo profile_name,profile_location > "$work/profiles.csv"
        set -- {input.members:q}
        for name in {params.members}; do
            copy_checked "$1" "$work/members/$name.parquet"
            echo "$name,$work/members/$name.parquet" >> "$work/profiles.csv"
            shift
        done
        for s in {params.samples}; do
            echo "$s,$PWD/results/profile/$s/${{s}}_profile.parquet" >> "$work/profiles.csv"
        done

        SECONDS=0
        # No --scope: with version 2 profiles the table route refuses one and
        # compares every genome; rule comparisons keeps the group's reference.
        zipstrain compare --profile-db "$work/profiles.csv" --run-dir "$work/run" \
            --method table --min-cov {params.min_cov} --ani-method {params.ani} \
            --calculate {params.calculate} --threads {threads} --execution-mode local
        compare_s=$SECONDS
        if [ ! -f "$work/run/all_comparisons.parquet" ]; then
            echo "zipstrain wrote no all_comparisons.parquet, though it exited 0" >&2
            exit 1
        fi

        # Who zipstrain compared: here every pair gets a row, even with no
        # shared positions, so the names in its output are that list.
        python -c 'import sys, pyarrow.parquet as pq; t = pq.read_table(sys.argv[1], columns=["sample_1", "sample_2"]); print("\\n".join(sorted(set(t.column("sample_1").to_pylist()) | set(t.column("sample_2").to_pylist()))))' \
            "$work/run/all_comparisons.parquet" > {output.stored:q}.tmp
        mv {output.stored:q}.tmp {output.stored:q}
        printf '%s\\n' {params.samples} > {output.planned:q}
        mv "$work/run/all_comparisons.parquet" {output.export:q}

        if [ "$(file_state {input.members:q})" != "$before" ]; then
            echo "A SHIPPED MEMBER PROFILE CHANGED during this job: $before" >&2
            exit 1
        fi
        printf 'key\\tvalue\\nroute\\ttable\\nzipstrain_version\\t%s\\nsamples\\t%s\\ncompare_seconds\\t%s\\n' \
            "$(zipstrain --version | sed -n 's/.*version //p')" \
            "$(echo {params.samples} | wc -w | tr -d ' ')" "$compare_s" \
            > {output.status:q}
        """


# Our check of what zipstrain wrote, for either route, in the outer
# environment: seconds.
rule comparisons:
    input:
        export="results/compare/{group}/export.parquet",
        stored="results/compare/{group}/stored_samples.txt",
        planned="results/compare/{group}/planned_samples.txt",
    output:
        parquet="results/compare/{group}/comparisons.parquet",
        samples="results/compare/{group}/samples.tsv",
    localrule: True
    run:
        group = GROUP_BY_ID[wildcards.group]
        write_comparisons(
            Path(input.export),
            Path(input.stored),
            group,
            Path(input.planned).read_text().split(),
            COMPARE,
            "matrix" if group.has_store else "table",
            Path(output.parquet),
            Path(output.samples),
        )
