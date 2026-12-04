'''
validation_test_calibrate writes its results into the parameterisation's results folder, never into the library,
so running the tests leaves the library's committed files as they were; `calibrate keep` copies a run's results
into the parameterisation, to commit.
'''
import json
import os
from types import SimpleNamespace

import pytest
from libcuflynx.utilities import parameters_file as pf

from physiome_modules_testing import calibrate
from physiome_modules_testing.library import Parameterisation, read_parameters


def _parameterisation(tmp):
    d = os.path.join(tmp, 'modules', 'chamber', 'versions', 'v1')
    version = SimpleNamespace(key='chamber/v1', parameterisations_dir=os.path.join(d, 'parameterisations'),
                              results_dir=os.path.join(d, 'results'))
    inst = Parameterisation(version=version, name='fit')
    version.parameterisation = lambda name: inst
    os.makedirs(inst.dir)
    pf.write_parameters_file(inst.parameters_path, dict(pf.new_document(), E_A={
        'value': 1, 'units': 'dimensionless', 'data_reference': 'its own', 'sourced': 'yes'}))
    return inst


def _calibrate(inst):
    cm = SimpleNamespace(parameterisation=inst, component=SimpleNamespace(key=inst.version.key),
                         parameters=lambda: read_parameters(inst.parameters_path))
    calibrate.write_calibrated(cm, {'E_A': 2.5}, {'method': 'CMA-ES', 'runs': [{'cost': 0.1}]}, True, 'E_A=2.5')


def test_a_calibration_writes_its_results_outside_the_library(tmp_path):
    inst = _parameterisation(str(tmp_path))
    before = sorted(os.listdir(inst.dir))
    _calibrate(inst)
    assert sorted(os.listdir(inst.dir)) == before
    assert os.path.dirname(inst.calibrated_parameters_result_path) == inst.results_dir
    assert [float(p.value) for p in read_parameters(inst.calibrated_parameters_result_path)] == [2.5]
    with open(inst.calibration_result_path) as f:
        assert json.load(f)['calibrated_parameters'] == {'E_A': 2.5}


def test_keep_copies_a_calibration_into_the_parameterisation(tmp_path):
    inst = _parameterisation(str(tmp_path))
    with pytest.raises(FileNotFoundError, match='run the calibration'):
        calibrate.keep(inst.version, 'fit')
    _calibrate(inst)
    written = calibrate.keep(inst.version, 'fit')
    assert written == [inst.calibrated_parameters_path, inst.calibration_path]
    for result, kept in zip((inst.calibrated_parameters_result_path, inst.calibration_result_path), written):
        with open(result) as a, open(kept) as b:
            assert a.read() == b.read()
