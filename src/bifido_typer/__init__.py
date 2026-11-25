"""Identify commercial Bifidobacterium probiotic strains in shotgun metagenomes."""

from importlib.metadata import version

__version__ = version("bifido-typer")

# The version that built the database. 2.x rejects 1.x inputs, so this is a
# property of the data, not a preference. The environment that actually installs
# it is workflow/envs/zipstrain.yaml; a test keeps the two equal.
ZIPSTRAIN_PIN = "1.3.0"
