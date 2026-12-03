"""
A component with delayed variables (delay_info in its module config): libcuflynx builds it only as C++
(model_type cpp) and refuses it in a CellML model, so CAM tests it like the other non-CellML components:
run_test generates the C++ model and checks it compiles, and the CellML checks and the PhLynx/CUFLynx
pipeline are not applicable.
"""
import pytest

from physiome_modules_testing import checks, phlynx, report
from physiome_modules_testing.library import load_version

VERSION = ('delay_test', 'ArgusUNPUBLISHED_v01')


def test_delay_info_version_is_not_cellml():
    v = load_version(*VERSION)
    assert checks.has_delay(v) and checks.is_non_cellml(v)
    assert report.not_applicable_reason(v, 'verification_test_BC') == checks.DELAY_NOT_APPLICABLE
    assert report.not_applicable_reason(v, 'phlynx_export_test') == phlynx.DELAY_REASON
    assert report.not_applicable_reason(v, 'cuflynx_simulate_test') == phlynx.DELAY_REASON
    assert report.not_applicable_reason(v, 'run_test') is None


def test_delay_info_run_test_generates_cpp(tmp_path, monkeypatch):
    pytest.importorskip('libcuflynx')
    monkeypatch.setattr(checks, 'result_path', lambda c, test, p=None: str(tmp_path / f'{test}.json'))
    monkeypatch.setattr(checks, 'plot_path', lambda c, name, p=None: str(tmp_path / f'{name}.png'))
    cm = checks.ComponentModel(load_version(*VERSION), str(tmp_path))
    r = checks.run_test(cm)
    assert r.status == checks.PASSED, r.message
    assert 'delayed variables' in r.message and 'model0d.cpp' in r.metrics['generated']
