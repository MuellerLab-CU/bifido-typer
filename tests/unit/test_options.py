import pytest

from bifido_typer.stages.options import keep_setting


@pytest.mark.parametrize(
    "value, kept", [(True, True), (False, False), ("true", True), ("false", False)]
)
def test_keep_from_the_config_file_or_the_command_line(value, kept):
    assert keep_setting("keep_bams", value) is kept


@pytest.mark.parametrize("value", ["yes", "True", "1", 1, 0, None, ""])
def test_keep_refuses_anything_that_might_mean_either(value):
    with pytest.raises(ValueError, match="keep_profiles is .*; expected true or false"):
        keep_setting("keep_profiles", value)
