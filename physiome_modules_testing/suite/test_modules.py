"""
The standard V&V tests: per version (module_type/version) for verification, and per
parameterisation (module_type/version/parameterisation) for validation.

    pytest                                        # every reviewed version
    pytest --module Lotka_Volterra                # one module_type and those nested in it (or a category: --module cell)
    pytest --component Lotka_Volterra/Lotka1925_v01          # one version
    pytest -m "not slow"                          # skip calibration

Each test writes its result JSON and plots into the version's results/ and plots/, which the
report generator (python -m physiome_modules_testing.report) turns into <module_type>_<version>.html and
<module_type>.html.
"""
import pytest

from physiome_modules_testing import bondgraph, checks, reduction, sources, supermodule
from physiome_modules_testing.library import load_version

pytestmark = pytest.mark.module_vv


def _assert(result, version, parameterisation=None):
    if result.status == checks.PASSED:
        return
    if result.status == checks.PARTIAL:
        # met what the model allows but not the full criterion: not a failure (the report shows Partial)
        import warnings
        warnings.warn(f'{result.test} partial: {result.message}')
        return
    if result.status in (checks.SKIPPED, checks.PENDING, checks.NOT_APPLICABLE):
        pytest.skip(f'{result.status}: {result.message}')
    # A failure listed under expected_failures in the spec is a recorded known issue: it
    # stays 'failed' in the results and the report, but does not fail the run.
    known = checks.expected_failure(version, result.test, parameterisation)
    detail = '\n'.join(str(d) for d in result.details[:20])
    if known:
        pytest.xfail(f'known issue: {known} ({result.message})')
    pytest.fail(f'{result.message}\n{detail}', pytrace=False)


# ---- per version --------------------------------------------------------------------------------

def review_test(component_key):
    # no model: whether the version has been reviewed (a version not reviewed yet fails)
    version = load_version(*component_key)
    _assert(checks.review_check(version), version)


def run_test(component_model):
    _assert(checks.run_test(component_model), component_model.component)


def verification_test_invariants(component_model):
    _assert(checks.verification_test_invariants(component_model), component_model.component)


def verification_test_BC(component_model):
    _assert(checks.verification_test_BC(component_model), component_model.component)


def verification_test_timestep(component_model):
    _assert(checks.verification_test_timestep(component_model), component_model.component)


def verification_test_rhs(component_model):
    _assert(checks.verification_test_rhs(component_model), component_model.component)


def stability_test(component_model):
    _assert(checks.stability_test(component_model), component_model.component)


def data_sources_test(component_key):
    # no model: every calibration and validation data item has a source (physiome_modules_testing.sources;
    # modules/README.md, "Data sources")
    version = load_version(*component_key)
    _assert(sources.check(version), version)


# ---- bond graphs (N/A for a version without a CellDL bond graph) ----------------------------------

def bondgraph_celldl_test(component_key):
    version = load_version(*component_key)
    _assert(checks.save(version, bondgraph.celldl_check(version)), version)


def bondgraph_reactions_test(component_key):
    version = load_version(*component_key)
    _assert(checks.save(version, bondgraph.reactions_check(version)), version)


def bondgraph_cellml_test(component_key):
    version = load_version(*component_key)
    _assert(checks.save(version, bondgraph.cellml_check(version)), version)


# ---- reduced versions (N/A for a version with no reduced_from) ------------------------------------

def reduction_test(component_key, tmp_path):
    # the version against every version it was reduced from (physiome_modules_testing.reduction)
    version = load_version(*component_key)
    _assert(reduction.reduction_check(version, str(tmp_path)), version)


# ---- per parameterisation -----------------------------------------------------------------------

def validation_test_baseline(parameterisation_model):
    _assert(checks.validation_test_baseline(parameterisation_model), parameterisation_model.component,
            parameterisation_model.parameterisation)


@pytest.mark.slow
def validation_test_calibrate(parameterisation_model):
    _assert(checks.validation_test_calibrate(parameterisation_model), parameterisation_model.component,
            parameterisation_model.parameterisation)


# ---- supermodule versions -----------------------------------------------------------------------

def supermodule_structure_test(supermodule_key):
    version = load_version(*supermodule_key)
    _assert(supermodule.structure_check(version), version)


@pytest.mark.system_model
def supermodule_equivalence_test(equivalence_key, tmp_path):
    mt, v, model = equivalence_key
    version = load_version(mt, v)
    entry = next(e for e in version.spec['supermodule']['equivalent'] if e['model'] == model)
    _assert(supermodule.equivalence_check(version, entry, str(tmp_path)), version)
