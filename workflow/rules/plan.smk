# Stage 2's plan: which samples are compared within which species group
# (bifido_typer.stages.grouping).
#
# A checkpoint, so that Snakemake reads the plan before deciding the comparison
# jobs. Each comparison then depends on its own samples' profiles, not on this
# file: Snakemake deletes a job's outputs before running it, so this file is
# rewritten whenever any sample changes, and anything taking it as an input
# would be redone for every group. Measured on a toy workflow (2026-12-02):
# with a plain rule, adding one sample recompared both groups; with this, only
# the one the sample joined.

from bifido_typer.stages.grouping import write_plan


checkpoint group_plan:
    input:
        presence=expand("results/typing/{sample}/presence.tsv", sample=SAMPLES),
        groups=DB.tables / "species_groups.tsv",
    output:
        "results/groups/plan.tsv",
    # Reads a few small tables: not worth a cluster job of its own.
    localrule: True
    run:
        write_plan(
            GROUPS,
            {s: Path(f"results/typing/{s}/presence.tsv") for s in SAMPLES},
            Path(output[0]),
        )
