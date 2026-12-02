# What every rule shares: the project's config, its samples and its database.
# Read once, when Snakemake reads the workflow, so that a problem with any of
# them stops the run before a single job starts.

from pathlib import Path

from bifido_typer.database.groups import read_groups
from bifido_typer.database.layout import open_layout
from bifido_typer.database.manifest import read_manifest
from bifido_typer.project.samplesheet import read_samplesheet
from bifido_typer.stages.comparing import (
    check_sample_names,
    compare_settings,
    workdir_setting,
)
from bifido_typer.stages.mapping import mapping_settings, quality_flag
from bifido_typer.stages.options import keep_setting
from bifido_typer.stages.profiling import profile_settings
from bifido_typer.stages.reporting import report_folder, thresholds

DB = open_layout(Path(config["db"]))
MANIFEST = read_manifest(DB.manifest)
# A database this version cannot map or profile for stops here.
MAPPING = mapping_settings(DB, MANIFEST)
PROFILING = profile_settings(DB, MANIFEST)
QUALITY = quality_flag(config["quality_encoding"])
# The species groups: fixed by the database, so known before any job runs.
GROUPS = read_groups(DB.tables / "species_groups.tsv")
GROUP_BY_ID = {group.group_id: group for group in GROUPS}
# A database this version cannot compare for stops here too.
COMPARE = compare_settings(MANIFEST)
# Where a comparison works on its copy of a store: (environment variable, path).
COMPARE_WORKDIR = workdir_setting(config.get("compare_workdir", ""))
# The report's thresholds; a setting zipstrain cannot honour stops the run here.
REPORT = thresholds(config.get("popani", 99.999), config.get("min_positions", 500000))

# Absent in configs written before they existed. Deleting a BAM can cost a
# remap, never change a result, so false is safe there. A profile is what the
# comparison reads, and remaking one means mapping again: kept unless asked.
KEEP_BAMS = keep_setting("keep_bams", config.get("keep_bams", False))
KEEP_PROFILES = keep_setting("keep_profiles", config.get("keep_profiles", True))

# The FASTQs were read when the sheet was made (init); here only the sheet is.
SAMPLES = {
    s.sample: s for s in read_samplesheet(Path(config["samples"]), check_reads=False)
}
check_sample_names(SAMPLES, GROUPS)


def bam_output(path):
    """A BAM is deleted once nothing needs it, unless keep_bams is true."""
    return path if KEEP_BAMS else temp(path)


def profile_output(path):
    """A profile folder is deleted once nothing needs it, unless keep_profiles."""
    return directory(path) if KEEP_PROFILES else temp(directory(path))
