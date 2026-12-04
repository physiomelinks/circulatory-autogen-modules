# The suite lives in the package (physiome_modules_testing/suite/test_structure.py), so other repos can run it too.
from physiome_modules_testing.suite.test_structure import *  # noqa: F401,F403
from physiome_modules_testing.suite import test_structure as structure


def _model(tmp_path, files):
    mdir = tmp_path / 'cell'
    for f in ('cell_module_array.json', 'cell_system.yaml', *files):
        (mdir / f).parent.mkdir(parents=True, exist_ok=True)
        (mdir / f).write_text('{}')
    return mdir


def _problems(mdir):
    problems = []
    structure._check_system_model(str(mdir), problems)
    return [p.split(': ', 1)[1].split(' (')[0] for p in problems]


def test_system_model_holds_its_parameter_sets_in_parameterisations(tmp_path):
    """A system model's values are its default set, parameterisations/default/default_parameters.json; a
    parameters file beside the module array, or no default set, is refused."""
    mdir = _model(tmp_path, ['parameterisations/default/default_parameters.json', 'reference/cell.cellml'])
    assert _problems(mdir) == []
    (mdir / 'cell_parameters.json').write_text('{}')
    (mdir / 'parameterisations' / 'default' / 'default_parameters.json').unlink()
    (mdir / 'parameterisations' / 'other').mkdir()
    assert _problems(mdir) == ['unexpected file cell_parameters.json', 'missing default_parameters.json',
                               'unexpected directory other']


def test_system_model_holds_its_calibration_workflow_beside_its_default_set(tmp_path):
    """A model with a calibration workflow holds it in parameterisations/default/, beside its result and the
    calibration's record, with its functions file, obs_data, protocols/ and SOURCES.md; uncalibrated/ holds only
    the values it starts from (and notes). Workflow files beside the module array or in uncalibrated/, a workflow
    without an uncalibrated set, or an uncalibrated set without a workflow, are refused."""
    mdir = _model(tmp_path, ['parameterisations/default/default_parameters.json',
                             'parameterisations/default/default_calibration.json',
                             'parameterisations/default/cell_calibration_workflow.json',
                             'parameterisations/default/cell_operation_funcs.py',
                             'parameterisations/default/cell_obs_data.json',
                             'parameterisations/default/protocols/fig1_obs_data.json',
                             'parameterisations/default/SOURCES.md',
                             'parameterisations/uncalibrated/uncalibrated_parameters.json',
                             'parameterisations/uncalibrated/notes.md'])
    assert _problems(mdir) == []
    unc = mdir / 'parameterisations' / 'uncalibrated'
    (mdir / 'cell_calibration_workflow.json').write_text('{}')
    (mdir / 'protocols').mkdir()
    (unc / 'cell_operation_funcs.py').write_text('')
    (unc / 'cell_obs_data.json').write_text('{}')
    (unc / 'protocols').mkdir()
    (mdir / 'parameterisations' / 'default' / 'helpers.py').write_text('')
    (mdir / 'parameterisations' / 'default' / 'workflows').mkdir()
    assert _problems(mdir) == ['unexpected file cell_calibration_workflow.json', 'unexpected file helpers.py',
                               'unexpected directory workflows', 'unexpected file cell_obs_data.json',
                               'unexpected file cell_operation_funcs.py', 'unexpected directory protocols',
                               'unexpected directory protocols']


def test_a_calibration_workflow_and_an_uncalibrated_set_come_together(tmp_path):
    with_workflow = _model(tmp_path / 'a', ['parameterisations/default/default_parameters.json',
                                            'parameterisations/default/cell_calibration_workflow.json'])
    assert _problems(with_workflow) == ['missing directory uncalibrated/']
    without = _model(tmp_path / 'b', ['parameterisations/default/default_parameters.json',
                                      'parameterisations/uncalibrated/uncalibrated_parameters.json'])
    assert _problems(without) == ['uncalibrated/ without default/cell_calibration_workflow.json']


def test_version_may_hold_a_phlynx_annotations_sidecar(tmp_path):
    """A version may hold PhLynx's annotation sidecar, {module_type}_{version}_annotations.ttl; another .ttl is
    refused."""
    for f in ('chamber_v1_annotations.ttl', 'chamber_v1_bondgraph.ttl', 'chamber_v1_notes.ttl'):
        (tmp_path / f).write_text('')
    problems = []
    structure._check_files('version', str(tmp_path), {'module_type': 'chamber', 'version': 'v1'}, problems)
    assert [p.split(': ', 1)[1].split(' (')[0] for p in problems if 'unexpected' in p] == [
        'unexpected file chamber_v1_notes.ttl']
