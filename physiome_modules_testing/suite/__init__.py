"""
physiome_modules_testing's test suite, for this library and any repo laid out the same way (modules/README.md).

    test_structure       static checks: directory schema, config <-> CellML, units, uniqueness, manifests
    test_modules         per-version verification and per-parameterisation validation (libcuflynx)
    test_systems         system models (system_models/): run, reproduce the reference, invariants
    test_phlynx          the PhLynx -> .omex -> CUFLynx pipeline, per version
    test_parameterisation_omex   each parameterisation's COMBINE archive in CUFLynx

Run them with ``pytest --pyargs physiome_modules_testing.suite`` (or one module of it), or from a test file of
your own: ``from physiome_modules_testing.suite.test_modules import *``. The plugin physiome_modules_testing.pytest_plugin
(registered on install) provides the options, parametrisation and fixtures; physiome_modules_testing.paths says
which repo is tested.
"""
