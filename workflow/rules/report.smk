# Stage 3, the report: every compared group's results, called against the
# thresholds and summarised (bifido_typer.stages.reporting).
#
# The thresholds are in the path, so the report for other settings is just
# another target, and only the report runs again for it:
#   snakemake ... results/report/popani99.99/minpos300000/hit_summary.tsv

from bifido_typer.stages.reporting import provenance_of, thresholds, write_report


def report_inputs(wildcards):
    """Every input, named: which groups exist is known from the plan."""
    plan = Path(checkpoints.group_plan.get().output[0])
    compared = groups_to_compare(plan, has_store=True)
    compared += groups_to_compare(plan, has_store=False)
    return {
        "plan": str(plan),
        "comparisons": [f"results/compare/{g}/comparisons.parquet" for g in compared],
        "statuses": [f"results/compare/{g}/samples.tsv" for g in compared],
        "within": [
            str(DB.store(g) / "within_group.parquet")
            for g in compared
            if GROUP_BY_ID[g].has_store
        ],
    }


rule report:
    input:
        unpack(report_inputs),
        presence=expand("results/typing/{sample}/presence.tsv", sample=SAMPLES),
        profiles=expand("results/profile/{sample}", sample=SAMPLES),
        meta=DB.tables / "typing_genome_meta.tsv",
    output:
        summary="results/report/popani{popani}/minpos{minpos}/hit_summary.tsv",
        hits="results/report/popani{popani}/minpos{minpos}/typing_hits.parquet",
        clusters="results/report/popani{popani}/minpos{minpos}/hit_clusters.tsv",
        matrix="results/report/popani{popani}/minpos{minpos}/identical_hit_matrix.parquet",
        samples="results/report/popani{popani}/minpos{minpos}/sample_summary.tsv",
        provenance="results/report/popani{popani}/minpos{minpos}/provenance.tsv",
    wildcard_constraints:
        popani=r"[0-9]+(\.[0-9]+)?",
        minpos=r"[0-9]+",
    # A job of its own, not a local rule: it holds every table in memory, and
    # with thousands of samples the matrix alone runs to millions of rows, too
    # much for the node Snakemake was started on. Memory and time are set in
    # the profile; this records what it used.
    benchmark:
        "results/benchmarks/report/popani{popani}_minpos{minpos}.tsv"
    run:
        settings = thresholds(wildcards.popani, wildcards.minpos)
        folder = Path(output.summary).parent
        write_report(
            folder=folder,
            samples=list(SAMPLES),
            plan_path=Path(input.plan),
            compare_dir=Path("results/compare"),
            typing_dir=Path("results/typing"),
            profile_dir=Path("results/profile"),
            groups=GROUPS,
            meta_path=Path(input.meta),
            within_paths={
                g.group_id: DB.store(g.group_id) / "within_group.parquet"
                for g in GROUPS
                if g.has_store
            },
            settings=settings,
            provenance=provenance_of(
                manifest=MANIFEST,
                database=DB.root,
                settings=settings,
                workflow_dir=Path(workflow.basedir),
                profile_dir=Path("results/profile"),
                samples=list(SAMPLES),
            ),
        )
