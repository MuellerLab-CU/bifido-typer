# What every rule shares: the project's config, its samples and its database.
# Read once, when Snakemake reads the workflow, so that a problem with any of
# them stops the run before a single job starts.

from pathlib import Path

from bifido_typer.database.layout import open_layout
from bifido_typer.database.manifest import read_manifest
from bifido_typer.project.samplesheet import read_samplesheet
from bifido_typer.stages.mapping import (
    keep_bams_setting,
    mapping_settings,
    quality_flag,
)

DB = open_layout(Path(config["db"]))
MANIFEST = read_manifest(DB.manifest)
# A database this version cannot map for stops here.
MAPPING = mapping_settings(DB, MANIFEST)
QUALITY = quality_flag(config["quality_encoding"])

# Absent in configs written before it existed. False is the safe side: deleting
# an intermediate BAM can cost a remap, never change a result.
KEEP_BAMS = keep_bams_setting(config.get("keep_bams", False))

# The FASTQs were read when the sheet was made (init); here only the sheet is.
SAMPLES = {
    s.sample: s for s in read_samplesheet(Path(config["samples"]), check_reads=False)
}


def bam_output(path):
    """A BAM is deleted once nothing needs it, unless keep_bams is true."""
    return path if KEEP_BAMS else temp(path)
