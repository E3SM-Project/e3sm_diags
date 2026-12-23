from __future__ import annotations

from e3sm_diags.parameter.core_parameter import CoreParameter
from e3sm_diags.viewer.default_viewer import create_metadata


def test_create_metadata_command_includes_short_names():
    parameter = CoreParameter()
    parameter.sets = ["lat_lon"]
    parameter.short_test_name = "short_test"
    parameter.short_ref_name = "short_ref"

    (command,) = create_metadata(parameter).values()

    assert "--short_test_name 'short_test'" in command
    assert "--short_ref_name 'short_ref'" in command
