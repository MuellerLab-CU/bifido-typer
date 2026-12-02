"""Settings of config.yaml that the workflow reads, as their values."""


def keep_setting(key: str, value: object) -> bool:
    """A keep_* setting of config.yaml: true or false.

    YAML gives a bool; `snakemake --config keep_bams=true` gives the text
    "true" (Snakemake 9.24.0), so both spellings are taken, and nothing else:
    "yes" or 1 might be meant either way.
    """
    if isinstance(value, bool):
        return value
    if value in ("true", "false"):
        return value == "true"
    raise ValueError(f"config.yaml: {key} is {value!r}; expected true or false")
