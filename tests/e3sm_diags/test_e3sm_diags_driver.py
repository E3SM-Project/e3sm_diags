import pytest

from e3sm_diags.e3sm_diags_driver import (
    ProvPaths,
    _log_diagnostic_run_info,
    _run_serially,
    _run_with_dask,
)
from e3sm_diags.logger import _setup_child_logger
from e3sm_diags.parameter.core_parameter import CoreParameter

logger = _setup_child_logger("e3sm_diags.e3sm_diags_driver", propagate=True)


def test_log_resolved_data_paths(tmp_path, monkeypatch, caplog):
    monkeypatch.chdir(tmp_path)
    data = tmp_path / "model"
    data.mkdir()
    (tmp_path / "climo").symlink_to(data, target_is_directory=True)
    first = CoreParameter()
    first.test_data_path = "climo"
    first.reference_data_path = "obs"
    second = CoreParameter()
    second.test_data_path = "other"
    paths = ProvPaths(
        results_dir="results",
        log_path="run.log",
        parameter_files_path=None,
        python_script_path=None,
        env_yml_path=None,
        index_html_path=None,
    )

    with caplog.at_level("INFO"):
        _log_diagnostic_run_info(paths, [first, first, second])

    assert caplog.text.count(f"Test Data Path: {data.resolve()}\n") == 1
    assert f"Test Data Path: {tmp_path.resolve() / 'other'}\n" in caplog.text
    assert f"Reference Data Path: {tmp_path.resolve() / 'obs'}\n" in caplog.text
    assert caplog.text.count("Reference Data Path:") == 1
    assert first.test_data_path == "climo"


class TestRunDiag:
    @pytest.mark.xfail
    def test_run_diag_serially_returns_parameters_with_results(self):
        # FIXME: This test will fail while we refactor sets and utilities. It
        # should be fixed after all sets are refactored.
        parameter = CoreParameter()
        parameter.sets = ["lat_lon"]

        results = _run_serially([parameter])
        expected = [parameter]

        # NOTE: We are only testing that the function returns a list of
        # parameter objects, not the results themselves. There are integration
        # tests validates the results.
        assert results == expected

    @pytest.mark.xfail
    def test_run_diag_with_dask_returns_parameters_with_results(self):
        # FIXME: This test will fail while we refactor sets and utilities. It
        # should be fixed after all sets are refactored.
        parameter = CoreParameter()
        parameter.sets = ["lat_lon"]

        results = _run_with_dask([parameter])

        expected_parameter = CoreParameter()
        expected_parameter.sets = ["lat_lon"]
        expected_parameter.current_set = "lat_lon"
        expected_parameter.test_name_yrs = ""
        expected_parameter.ref_name_yrs = ""
        expected_parameter.model_only = False
        expected = [expected_parameter]

        # NOTE: We are only testing that the function returns a list of
        # parameter objects, not the results themselves. There are integration
        # tests validates the results.
        assert results[0].__dict__ == expected[0].__dict__

    @pytest.mark.xfail
    def test_run_diag_with_dask_raises_error_if_num_workers_attr_not_set(
        self,
    ):
        # FIXME: This test will while we refactor sets and utilities. It should
        # be fixed after all sets are refactored.
        parameter = CoreParameter()
        parameter.sets = ["lat_lon"]
        del parameter.num_workers

        with pytest.raises(ValueError):
            _run_with_dask([parameter])
