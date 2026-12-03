# Circulatory Autogen Modules

The module library for [circulatory_autogen / libcuflynx](https://github.com/physiomelinks/circulatory_autogen) and Phlynx. Every module version is verified, and every parameterisation validated, with libcuflynx; each module_type and each version gets an HTML report covering its equations, parameters and test results.

**Using the library** (browse the reports, use a module from CUFLynx, PhLynx or libcuflynx, cite it): see [USER_GUIDE.md](USER_GUIDE.md). The published reports are at https://physiomelinks.github.io/physiome-modules/. **Adding or changing a module**, with a worked example: [modules/README.md](modules/README.md#adding-things).

Phlynx loads the versions listed in `manifests/index.json` (and `vitalworkshop.json`). `manifests/all.json` lists every version. Rebuild the manifests with `make manifests` after adding a version.

## Layout

**[`modules/README.md`](modules/README.md) documents the library in full**: the layout, the placement and naming rules, versions, parameterisations and instances, supermodule versions, what is tested per version and per parameterisation, and the directory schema (`modules/directory_schema.json`, checked by `tests/test_structure.py`). In short:

```
modules/<category>/<module_type>/                    (or modules/<module_type>/, e.g. heart)
  <module_type>.html                                 report across the versions (generated)
  <nested module_type>/                              module_types used only within this one (same layout)
  versions/<version>/                                version == the config entry's module_subtype
    <module_type>_<version>_modules.cellml / _modules_config.json / _units.cellml
    <module_type>_<version>_verification_config.json   what the checks run (JSON)
    <module_type>_<version>_tests.yaml               review and record-keeping
    <module_type>_<version>_references.bib           BibTeX entries the parameters cite
    risk/                                            joint failure-risk samples + classifier (committed)
    parameterisations/<p>/                           parameter sets; p == obs_data_name
      <p>_parameters.json                            nested values {value, units, data_reference, sourced}
      <p>_obs_data.json, _params_for_id.json, ...     calibration data and results
system_models/<category>/<model>/                    whole models built from the library
```

Three words name what a model is built from:

- a **version** is different maths: its own CellML, config and tests (`versions/<version>/`);
- a **parameterisation** is the same maths with other values: one named parameter set of a version, with its data, calibration and source figures, in `versions/<version>/parameterisations/<name>/`. The config's `default_parameterisation` names the one used by default;
- an **instance** is one use of a version in a network: a module-array record (or a supermodule's submodule, a record of its own module array, which names no parameterisation). It names the parameterisation it uses with `"parameterisation"` (default: the version's `default_parameterisation`); several instances may share one parameterisation.

To use the library from libcuflynx, set these in `user_inputs.yaml` (on circulatory_autogen master; not yet in a release):

```yaml
module_library_dirs: [/path/to/physiome-modules/modules]
use_builtin_modules: false
```

## Reports

`python -m physiome_modules_testing.report` (`make report` / `make site`, also run by CI) builds the HTML at two levels from repo files alone: `<module_type>/<module_type>.html` lists every version with its test results and parameterisations, and `versions/<v>/<module_type>_<v>.html` is the version's page:
- equations from the CellML;
- ports and variables from the config;
- values, references, sourced flags and ranges from the default parameterisation's parameters;
- the bibliography from `<module_type>_<v>_references.bib`;
- invariants and validation settings from `<module_type>_<v>_verification_config.json`, notes and review from `<module_type>_<v>_tests.yaml`;
- a parameterisation table with each parameterisation's data, baseline and calibration results; each baseline and calibration test shows two columns, "From the paper" (the publication figures the data were read off, `source_figures/`) and "Model vs data" / "Calibration results" (one plot per data item), each figure beside the plots of the items its `source_figures.json` entry lists in `items` (modules/README.md, "Source figures");
- results and plots from the last test run;
- for a bond-graph version, its CellDL document drawn under the test overview (a section "Bond graph");
- "Open in" links under the header. **CellDL**, for a bond-graph version, opens its `<module_type>_<v>_bondgraph.svg` (in the version's directory) in the CellDL editor (`<editor>?open=celldl&name=<file name>#<base64>`). The editor is `https://physiomelinks.github.io/CellDLEditorComponent/` (`report.CELLDL_EDITOR_URL`), or `$PHYSIOME_MODULES_CELLDL_EDITOR_URL` when set when the report is built (e.g. a local build, `PHYSIOME_MODULES_CELLDL_EDITOR_URL=http://127.0.0.1:8475/`). A document whose link would pass 2 MB opens instead as `<editor>?open=<its absolute URL>` from a page served over http(s), which needs the server to allow the editor's origin (CORS; GitHub Pages does). **PhLynx** opens the version's test network as PhLynx exported it (`results/<module_type>_<v>_phlynx.omex`, kept by the PhLynx pipeline) at `https://phlynx.com/?open=omex#<base64>`; a supermodule shows N/A, as PhLynx has no supermodule form. Both carry the file in the URL's hash, standard base64 of its bytes, built by the page when the link is clicked (`physiome_modules_testing/templates/_open_in.js`); a page opened from disk may be blocked from reading the file, and then offers it to download instead. **Open in CUFLynx**, in the parameterisation table, opens the parameterisation's archive in the CUFLynx app (see `modules/README.md`, "CUFLynx archives").

The site index (`make site`) groups the module_types by category (heart, directly under `modules/`, is its own group), lists a nested module_type by its path (e.g. `neuron/soma/SN_membrane_soma` under `cell`) and links both levels.

Nothing else is needed to regenerate them.

## Tests

Each version (one config entry: `module_type`/`module_subtype`) is generated alone with libcuflynx at its default parameterisation's parameters. Every boundary condition becomes a parameter. The version then goes through the verification tests; each parameterisation goes through the validation tests, for whatever data it has (calibration is not applicable to a parameterisation without obs_data; the version's Calibration in the report overview fails when no parameterisation has calibration data; see `modules/README.md`):

| Test | What it checks |
|---|---|
| `run_test` | generates and simulates the version; every output finite |
| `verification_test_invariants` | the spec's invariants hold (exact solutions, conservation laws, bounds, delays) |
| `verification_test_BC` | sweeps each boundary condition and constant over a range (a supermodule: its globals and open boundary conditions); every run finite and invariants hold |
| `verification_test_timestep` | fixed-step integration of the generated right-hand side at halved steps converges at the scheme's order, and agrees with CVODE at tight tolerances |
| `verification_test_rhs` | the generated right-hand side equals reference values (the spec's `rhs_reference`, e.g. from the code a module was written from) at given times, states and parameters; N/A without one |
| `stability_test` | a matrix of solvers, tolerances and timesteps (CVODE, SciPy `solve_ivp`, fixed-step Euler/Heun/RK4); reports which work, and requires the declared-supported ones to work |
| `validation_test_baseline` | per parameterisation: model vs baseline data (NRMSE threshold) or scalar targets |
| `validation_test_calibrate` | per parameterisation: calibrate to its obs_data with libcuflynx parameter identification, predict held-out data, and write `<p>_calibrated_parameters.json` / `<p>_calibration.json` to the version's `results/parameterisations/<p>/`; `python -m physiome_modules_testing.calibrate keep <module_type>/<version> <p>` copies them into the parameterisation, to commit |

Supermodule versions run the same tests, generated alone and expanded into their submodules, plus `supermodule_structure_test` and `supermodule_equivalence_test` (the system model using them reproduces the one with the submodules written out). Their BC sweep varies only their global constants and the boundary conditions no internal connection closes (`bc_sweep.sweep: globals_and_bcs`, the supermodule default; `all` sweeps every parameter): each submodule's own parameters are swept in that submodule version's tests. PhLynx has no supermodule support, so their PhLynx export test fails as a recorded known issue.

Every version's report has the same test columns (Reviewed, Run, Invariants, BC sweep, Timestep, RHS reference, Stability, Calibration, PhLynx export, CUFLynx simulate, PhLynx equivalence, Supermodule structure, Supermodule reproduces, Coupled, Opens in CellDL, Reactions vs Rhea, CellDL = CellML, Reduction), then each parameterisation's Baseline, Calibrate and CUFLynx archive. The first row is the version with its default parameterisation; each other parameterisation has its own row, filled only in the parameterisation columns. A column that doesn't apply shows N/A with the reason, one that applies but hasn't run shows Not run, and only a test that ran and passed shows Passed. Partial (blue) means the test ran and is usable but short of the full criterion (e.g. a time-step order below the scheme's across a switch); it isn't a failure. A version with no calibration data of its own used inside supermodule versions shows "Pass in super" / "Fail in super" for Calibration, from those supermodules; a component used in supermodule versions likewise shows their Supermodule structure and reproduces results. See [modules/README.md](modules/README.md) for the full rules.

A version whose bond graph is a CellDL document, `<module_type>_<version>_bondgraph.svg` in its directory, has three more tests; for any other version all three are N/A:

- `bondgraph_celldl_test`: the document opens in the CellDL editor. It is SVG whose `celldl-rdf-metadata` is Turtle BG-RDF with one bond-graph model, every element and connection is drawn, nothing is drawn that the RDF lacks, and `<module_type>_<version>_bondgraph.ttl`, when there is one, is the same graph. With `BG_TOOLS` set to a BG-Tools checkout (with its `.venv`), bg2cellml also makes CellML from it.
- `bondgraph_reactions_test`: every reaction annotated with a Rhea reaction has Rhea's participants and stoichiometry. A reaction carries `bqbiol:isVersionOf <https://identifiers.org/rhea:N>` (Rhea's undirected reaction), or `bqbiol:hasPart` one for each reaction a lumped one combines; its species carry `bqbiol:is <https://identifiers.org/CHEBI:N>` (the charge state Rhea uses) and `bqbiol:isPartOf` a GO compartment. The CellDL editor's Annotations panel writes them. The bond counts must be Rhea's coefficients, allowing the reverse direction and one common factor; a transport reaction's in and out are matched to its two compartments, a polymer counts the units it gains, and a lumped reaction is compared by its net equation. A difference only in H+ or H2O is a warning, any other fails, and the test is Pending while some reactions are not annotated.
- `bondgraph_cellml_test`: with both a CellDL document and a CellML file, they are the same model: the CellML the converter makes from the document simulates as the saved CellML does (`modules/README.md`).

A version reduced from other versions says so in its verification config (`reduced_from`, `reduction_method`; `modules/README.md`, "Reduced versions") and has one more test, N/A for any other version:

- `reduction_test`: the version is run beside each version it was reduced from, at the operating points the entry gives, and the outputs it names must agree within the entry's `rtol` and `atol`.

Rhea's reactions come from a cache in the package, `physiome_modules_testing/data/rhea/`, so the tests never go online. Add or refresh entries with `python -m physiome_modules_testing.rhea fetch --annotated` (every Rhea reaction the library annotates) or `fetch <id> ...`, and look up candidates with `python -m physiome_modules_testing.rhea find CHEBI:4167 CHEBI:30616` (the Rhea reactions with all these participants).

`tests/test_structure.py` holds fast static checks: the directory schema, config ↔ CellML consistency, units, library-wide uniqueness and manifest paths. Known defects are listed under `known_issues` in a version's spec. They show as xfail until fixed.

A version whose spec has `reviewed: false` still runs in CI, but its failures don't fail the build.

## Parameter ranges

Each parameter's **tested range** is set in `<module_type>_<version>_verification_config.json`:
- `bc_sweep.ranges.<param>` as `[min, max]`, or `{min, max, points, scale: log}`;
- otherwise `bc_sweep.factors` × the nominal value.

`verification_test_BC` varies each parameter over its tested range with the others at nominal, and fails if any run fails. `make risk` samples all parameters together over the same ranges. The report shows the tested range and the **validated values** for each parameter; the validated values are the spread of values that matched data in passing validation tests.

To check a system model's parameters against the modules it uses:

```bash
python -m physiome_modules_testing.ranges check --module-array my_module_array.json --parameters my_parameters.json
```

This lists each value as inside or outside its tested range and validated spread (over all the version's parameterisations), and estimates the failure risk near the values from the `make risk` samples. It exits non-zero if any value is outside a tested range.

## Failure risk over the joint parameter space

The BC sweep varies one parameter at a time, so it doesn't cover combinations. `make risk MODULE=<module_type or category>` samples every parameter together, using a scrambled Sobol sequence over the same box the sweep uses. Each sample counts as a failure if the run errors, an output is non-finite, or an invariant is violated.

The analysis reports, for each version:
- the overall failure probability with a 95% interval; if no sample fails, an upper bound of 3/N;
- a failure-risk curve for each parameter;
- each parameter's η²: the share of the failure variance it explains on its own, which ranks what drives failures;
- a breakdown by failure mode;
- a corner plot of pairwise failure rates.

The results are committed in each version's `risk/` (`<module_type>_<version>_risk.json` and `_risk_samples.npz`, tens of KB each), so they're available on any clone. The JSON includes a failure classifier: logistic regression on quadratic terms of the box coordinates, stored as plain coefficients, with its 5-fold cross-validated AUC. It gives P(fail) at any parameter set in the box.

The version report shows all of this, regenerating the plots from the committed samples. The site index lists each module_type's highest version risk. `ranges check` also estimates the failure risk near a system model's parameter values from the stored samples. On GitHub, run the workflow manually with "risk" ticked to include it in the published reports.

## System models

`system_models/<category>/<model>/` (at the repo root) holds circulatory_autogen's CellML models rebuilt from this library, with the heart as one heart supermodule version (cardiac clock, chambers and valves: `heart/cardiac_clock`, `heart/chamber`, `heart/valve`). `closed_loop_cvs/obsolete_3compartment` alone keeps circulatory_autogen's flat heart, as a check of the supermodule. System models are not modules or supermodules: they use the library. Every module-array record (an instance of a version) names a module_type, a version (`module_subtype`) and the parameterisation it uses (`"parameterisation": "default"`); the model's own parameters file wins over the parameterisation's values. Each directory contains:
- the module array and its parameter sets under `parameterisations/` (libcuflynx's nested JSON: instance, sub-instance, variable): `default/default_parameters.json`, the values it is generated with, and, for a model with a calibration workflow, the workflow and its data in `default/` and the values it starts from in `uncalibrated/` (its result is the default set: `modules/README.md`, "How system models use versions and parameterisations"). A supermodule instance's values are under its name there, written once from the version's template (its default parameterisation) by `cuflynx-upgrade supermodule-instances`; generation reads them, never the template;
- the original under `reference/`: circulatory_autogen's files with only the bib keys changed to this library's (`tools/bib_rekey_map.json`, applied by `tools/import_systems.py`; checked against the originals by `tests/test_structure.py`). Beside them, `reference/<model>.cellml` is the model circulatory_autogen generated from them with libcuflynx's built-in modules (flattened into one file), committed because libcuflynx no longer ships those modules; the equivalence test simulates it as it is, with its outputs named as the library model's. `python -m physiome_modules_testing.system write-reference [<category>/<model> ...]` rewrites them, with a libcuflynx that still has its built-ins (circulatory_autogen 0.7.x or master before their removal); `tests/test_structure.py` fails for an original without its CellML unless the spec expects its equivalence test to fail (the originals that don't generate in circulatory_autogen). A model whose original has a flat heart has no `reference/`: its spec sets `equivalence: {status: not_applicable, reason: ...}` and its notes say how its conversion to the heart supermodule was checked. `closed_loop_cvs/obsolete_3compartment` is the flat-heart check;
- a `<model>_system.yaml` spec. Its output names (`equivalence.output_map`, `ignore`) name a nested vessel by its path, `SN/soma/membrane/V` for the model's `SN__soma__membrane/V`; the flat form is accepted too.

The reference can instead be a ready CellML model, simulated as it is: for example the flattened model PhLynx exports, for a model first built in PhLynx. Set `equivalence.reference_cellml: reference/<file>.cellml` in the spec (a path relative to the model's directory), or put it at `reference/<model>.cellml` with no module array beside it. Its outputs are `<component>/<variable>` for every component except `environment`, `global_parameters` and `instance_parameters` (`equivalence.ignore_components` changes the list); `output_map`, `ignore`, `wrapped`, `reciprocal` and `tol` work as for an original. PhLynx names a vessel's component by the vessel's name, so its outputs match the library model's `<vessel>/<variable>` with no `output_map`.

`tests/test_systems.py` checks three things for each model:
- it runs;
- it reproduces the original, when it has one, with every logged output within 1e-6 at the spec's CVODE tolerances;
- its invariants hold.

Models whose original doesn't generate in circulatory_autogen carry `expected_failures` or `skip` with the reason. `tools/import_systems.py --ca-dir ../circulatory_autogen` re-imports them and never overwrites a spec.

Some system models are examples built from this library, with no circulatory_autogen original (equivalence `not_applicable`); their invariants check exact solutions instead:
- `system_models/diffusion/`: finite-volume diffusion meshes (`tools/build_diffusion_examples.py`).

Module arrays are JSON (`<model>_module_array.json`): a list of records in PhLynx's key names, e.g. `{"name": "venous_svc", "module_type": "venous", "module_subtype": "vp", "parameterisation": "default", "inp_instances": ["systemic_T"], "out_instances": ["heart", "volume_sum"]}`. libcuflynx reads them, and the CSV layout with the same columns. `tools/convert_module_arrays.py` converts CSV files; `physiome_modules_testing/module_array.py` reads either.

Supermodules are versions: `heart` version `Argus2026_v01` is the cardiac clock, four chambers and four valves, and `cell/neuron`, its nested `soma` and `varicosity` have `sympathetic` supermodule versions (see [`modules/README.md`](modules/README.md#supermodule-versions)). A supermodule version's config lists the submodule versions it is built from (`submodule_versions`); its instances and their internal connections are its own module array beside the config (`<module_type>_<version>_module_array.json`), and their parameter values its default parameterisation, nested by instance (the template a model's instance is copied from). A model uses one through one record:

```json
{"name": "heart", "module_type": "heart", "module_subtype": "Argus2026_v01", "parameterisation": "default",
 "per_submodule_inputs":  {"ra": ["venous_svc"], "la": ["pvn"]},
 "per_submodule_outputs": {"puv": ["par"], "aov": ["aortic_root"], "ra": ["volume_sum"], "rv": ["volume_sum"], "la": ["volume_sum"], "lv": ["volume_sum"]}}
```

The host's own vessels name `heart` in their `inp_instances` / `out_instances`. libcuflynx expands the record: each submodule becomes `heart__<submodule>` (`heart__ra`, `heart__aov`, …), the listed host modules are coupled to it, and the heart instance's values in the model's parameters file (`parameterisations/default/default_parameters.json`, under `heart`: `heart/ra/E_A`, a copy of the version's template made when the instance was) set the expanded submodules' parameters, over the supermodule's parameterisation's globals and each submodule version's default parameterisation. `python -m physiome_modules_testing.calibrate apply` writes a calibrated version's values into every instance of it, in the supermodule versions' templates and in the system models' parameters files. Every heart in `system_models/` is built this way. A chamber's vessel ports sum their flows (chamber `Liang2009NoVisco_v02`), so `ra` takes both venae cavae, and `la` an ASD shunt's outflow, with no junction. The version-level test (`pytest tests/test_modules.py -k supermodule`, also `make systems`) checks that `closed_loop_cvs/3compartment` reproduces `obsolete_3compartment`, the same model with circulatory_autogen's flat heart `vp_Ca` (to 1e-5, the 3compartment equivalence tolerance), and that `cellular/SN_simple_supermodules` reproduces `SN_simple`.

## PhLynx → CUFLynx pipeline

`tests/test_phlynx.py` checks that each version works end to end in the web tooling. Its three tests:
- `phlynx_export_test`: builds the version's test network in PhLynx, using PhLynx's own code from a checkout, run headlessly under Node and jsdom by `physiome_modules_testing/bridges/phlynx/export_omex.mjs`. It loads this library's modules and parameters, checks every connection was made, and exports the `.omex` PhLynx sends to CUFLynx. The export is kept with the version's results, `results/<module_type>_<version>_phlynx.omex` (gitignored; removed when an export fails), and the report's "Open in PhLynx" link opens it.
- `cuflynx_simulate_test`: imports that archive into a released CUFLynx binary through its HTTP API (`physiome_modules_testing/bridges/cuflynx/simulate_omex.py`) and simulates it.
- `phlynx_equivalence_test`: compares CUFLynx's run with libcuflynx's model of the same network, within 1e-6 at the output times both runs share.

A version passing all three gets the "PhLynx / CUFLynx compatible" tick in its report, on its module_type's page and in the site index.

```
make pipeline-setup                                  # jsdom for the bridge
make pipeline MODULE=coupling                        # a category or module_type; PHLYNX_DIR=../phlynx, CUFLYNX_BIN=~/software/CUFLynx
make pipeline PHLYNX_DIR=/path/to/phlynx CUFLYNX_BIN=/path/to/CUFLynx
```

The tests skip when Node (22.15 or newer), the PhLynx checkout (with `yarn install` done) or the CUFLynx binary isn't available. CI checks out PhLynx at `PHLYNX_REF` and downloads the latest CUFLynx Ubuntu release.

Parameters are applied with PhLynx's own `applyParametersToNodes` (`src/utils/parameters.js`, from PhLynx #595). For an older PhLynx checkout without it, the bridge falls back to a copy of `loadParametersData`.

## Using physiome_modules_testing in another repository

`physiome_modules_testing` tests, reports and builds manifests for any repo laid out like this one: a `modules/` directory with the same layout and files (`modules/<category>/<module_type>/versions/<version>/...`, see [`modules/README.md`](modules/README.md)), and optionally `system_models/`, `manifests/` and `reviews/` beside it. That repo's modules (and system models) may use this library's modules, e.g. a harness downstream of `inlet_flow` and `arterial_simple`, by listing this library as an **extra module library**.

**Install** (libcuflynx needs SUNDIALS and MPI, see "Running locally"). The `libcuflynx` extra installs libcuflynx at the git ref `requirements.txt` pins:

```bash
pip install "physiome-modules-testing[libcuflynx] @ git+https://github.com/physiomelinks/physiome-modules@<branch or tag>"
```

The package holds the code, the test suite, the PhLynx/CUFLynx bridges and a copy of the directory schema, not this library's modules. To use them, check out this repo too (a git submodule, or a clone at the same ref in CI) and point to its `modules/` as an extra library.

**Configure** in the repo's `pyproject.toml` (paths relative to that file):

```toml
[tool.physiome_modules_testing]
# root = "."                                      # the repo under test (default: this file's directory)
module_library_dirs = ["../physiome-modules/modules"]   # a modules/ directory, or a repo holding one
# [tool.physiome_modules_testing.manifests]                   # curated PhLynx manifests besides all.json (optional)
# "index.json" = ["vessels", "control"]
```

or with environment variables, which win over `pyproject.toml`: `PHYSIOME_MODULES_REPO_ROOT=/path/to/repo` and `PHYSIOME_MODULES_LIBRARY_DIRS=/path/to/physiome-modules/modules` (several separated by `:`), or the pytest options `--pm-root` and `--pm-library` (repeatable), which win over both. With none of them, the repo is the nearest directory at or above the working directory that has `modules/`. `python -m physiome_modules_testing.paths` prints what is in use and where it came from; pytest prints it in its header.

With extra libraries:
- only the repo's own `modules/` is tested, reported and put in its manifests;
- libcuflynx gets `module_library_dirs: [<repo>/modules, <extra libraries>...]` for every model physiome_modules_testing generates (a version alone or in its harness, system models, the C++ run, the PhLynx pipeline), so harnesses, supermodules and system models can name versions from any of them. A module_type may be in both (e.g. your own `arterial_simple` versions): each version is found in the library that has it;
- the structure checks look across all of them: component names, `(module_type, version)` pairs and units must not clash with the extra libraries' (libcuflynx merges them), and system-model records and harnesses may name their versions.

The repo's own `modules/directory_schema.json` is used when it has one, else the copy in the package (`physiome_modules_testing/data/directory_schema.json`).

**Tests.** The plugin `physiome_modules_testing.pytest_plugin` is registered on install, with the options `--module`, `--component`, `--include-unreviewed`, `--quick-unreviewed`, `--pm-root` and `--pm-library` and the test names (`run_test`, `verification_test_BC`, ...). Run the suite straight from the package:

```bash
pytest --pyargs physiome_modules_testing.suite.test_structure                      # static checks
pytest --pyargs physiome_modules_testing.suite.test_modules -m "not slow" --module control   # V&V (MODULE as here)
pytest --pyargs physiome_modules_testing.suite.test_systems                        # system models
pytest --pyargs physiome_modules_testing.suite                                     # everything, incl. the PhLynx pipeline
```

or from one-line test files, which keep `pytest tests/...`, `-k` and `testpaths` working as for your own tests:

```python
# tests/test_cam_modules.py (likewise test_cam_structure.py, test_cam_systems.py, ...)
from physiome_modules_testing.suite.test_modules import *  # noqa: F401,F403
```

The suite's modules are `test_structure`, `test_modules`, `test_systems`, `test_phlynx` and `test_parameterisation_omex`. A system model's reference can be a ready CellML model, e.g. the model PhLynx exports (see "System models").

**Reports and manifests** for the configured repo: `python -m physiome_modules_testing.report [--module X] [--site]` writes the pages into its `modules/` (and `site/`), `python -m physiome_modules_testing.manifests` writes its `manifests/*.json`. For the PhLynx/CUFLynx pipeline, the bridges ship in the package: install jsdom next to `physiome_modules_testing/bridges/phlynx` (`npm ci` there) or anywhere and set `JSDOM_DIR`, and set `PHLYNX_DIR` and `CUFLYNX_BIN` as here.

A minimal Makefile and CI job:

```make
PYTHON ?= venv/bin/python
# a checkout of physiome-modules (or set module_library_dirs in pyproject.toml instead)
PHYSIOME_MODULES_LIB ?= ../physiome-modules
export PHYSIOME_MODULES_LIBRARY_DIRS = $(PHYSIOME_MODULES_LIB)/modules
MODULE_ARGS = $(if $(MODULE),--module $(MODULE),)
structure: ; $(PYTHON) -m pytest --pyargs physiome_modules_testing.suite.test_structure
test:      ; $(PYTHON) -m pytest --pyargs physiome_modules_testing.suite.test_modules -m "not slow" $(MODULE_ARGS)
systems:   ; $(PYTHON) -m pytest --pyargs physiome_modules_testing.suite.test_systems
report:    ; $(PYTHON) -m physiome_modules_testing.report $(MODULE_ARGS)
manifests: ; $(PYTHON) -m physiome_modules_testing.manifests
```

```yaml
    steps:
      - uses: actions/checkout@v4
      - uses: actions/checkout@v4
        with: { repository: physiomelinks/physiome-modules, ref: <branch or tag>, path: _cam }
      - uses: actions/setup-python@v5
        with: { python-version: '3.11' }
      - run: sudo apt-get install -y -qq libopenmpi-dev openmpi-bin libsundials-dev build-essential
      - run: pip install "./_cam[libcuflynx]"     # physiome_modules_testing and libcuflynx at that checkout's ref
      - run: make structure test PHYSIOME_MODULES_LIB=$PWD/_cam PYTHON=python
```

## Running locally

libcuflynx needs SUNDIALS and MPI. On Ubuntu:

```bash
sudo apt-get install libsundials-dev libopenmpi-dev openmpi-bin build-essential
```

Then:

```bash
make setup                                   # venv + libcuflynx (pinned git ref) + physiome_modules_testing
make setup LIBCUFLYNX=../circulatory_autogen # ...or a local libcuflynx checkout
make structure                               # static checks
make test MODULE=Lotka_Volterra              # V&V tests for one module_type and those nested in it (MODULE=cell: a category; make test: all)
make test-all MODULE=Lotka_Volterra          # including slow calibration
make systems                                 # system models + supermodule versions
make heart-clock                             # the cardiac clocks' phase from the beat phase (docs/heart/cardiac_clock_phase.md)
make risk MODULE=Lotka_Volterra              # joint failure-risk analysis (on request)
make report MODULE=Lotka_Volterra            # -> modules/benchmarks/Lotka_Volterra/Lotka_Volterra.html + version pages
make serve                                   # build site/ as GitHub Pages serves it; http://localhost:8000
```

The reports open straight from disk. Plots load by relative path, and MathJax loads from a CDN.

`docs/` holds derivations behind module equations that the module files cannot carry (the schema allows no documents in `modules/`), each with the test that keeps it and the code in step: `docs/heart/cardiac_clock_phase.md` (the cardiac clocks' phase computed from the beat phase; `tests/test_cardiac_clock_phase.py`, `make heart-clock`, run in CI's structure job).

## Pull requests

Every pull request is a **module PR**, a **migration PR** or another PR, so a module review is a review of modules alone.

- **Module PR**: the title starts with `Module:` (e.g. `Module: heart chamber review`). It changes only module content: the module versions under `modules/` (their CellML, configs, tests.yaml, parameterisations, data, references and results), the system models in `system_models/`, the manifests generated from them in `manifests/` and the review records in `reviews/`.
- **Other PRs**: everything else (`physiome_modules_testing`, `tests/`, `tools/`, CI, documentation including `modules/README.md`, `modules/directory_schema.json`, the setup), and no module content. No `Module:` prefix. A change of this kind found during a module review goes in a PR of its own, and the module PR follows it (merge it first, then merge `main` into the module PR).
- **Migration PR**: the title starts with `Migration:` (e.g. `Migration: supermodule versions`). It may change both module content and everything else, for a format conversion that changes the module content together with the code that reads it.

The `PR scope` workflow (`tools/pr_scope.py`) fails a module PR that changes anything but module content, and any other PR (apart from a migration PR) that changes module content, and lists the files to move; `python tools/pr_scope.py "<title>" origin/main` checks a branch locally.

## CI

`.github/workflows/module-tests.yml` runs the structural checks and then, per top-level directory of `modules/` (`vessels`, `heart`, `cell`, ...: a category, or a module_type directly under `modules/` with its nested module_types), one job per stage: `vv` (V&V tests), `pipeline` (PhLynx -> CUFLynx) and `omex` (CUFLynx archives). A stage with more work is split into shards of whole module_types, about ten minutes each (`ci/shards.json`; `physiome_modules_testing/shards.py` balances them by the per-module_type seconds in `ci/test_durations.json`, refreshed from the jobs' JUnit artifacts with `python -m physiome_modules_testing.shards durations <stage> junit-*.xml`; `python -m physiome_modules_testing.shards plan` shows the split). Locally, `PYTEST_ARGS="--shard 2/4 --shard-stage vv"` runs one shard. Each job uploads its results, and the site job builds every report from them. CI runs on pushes to `main` and on pull requests (a push to a PR branch runs once). **Only changed versions are tested:** each job runs with `--changed-only`, which skips a version whose fingerprint (its files, the versions it depends on through its test networks and submodules, the system models it reproduces, and the shared inputs: `physiome_modules_testing`, `tests/`, `requirements.txt`, the libcuflynx commit and, for the pipeline and archive stages, the PhLynx commit and CUFLynx binary) matches its last run in the ledger, and whose last outcome was a pass or a failure of a version not reviewed yet; a reviewed version that failed always runs again (`physiome_modules_testing/ledger.py`). The ledger and the last results of every version are cached by the site job, which builds every report from them with this run's results on top. The weekly scheduled run, and a manual run with `full: true`, test every version and refresh the ledger. `python -m physiome_modules_testing.ledger status vv --module cell` shows what would run. The setup is two caches (`.github/actions/setup`, keys from `ci/setup_key.sh`, computed once by the `setup-cache` job, the only job that saves them; every other job restores them): the system libraries (`ci/apt-packages.txt`, with their dependency closure and the apt lists, keyed by the runner OS and that file, so a new runner image build never reruns apt: apt installs what the image lacks from the cached files) and the virtualenv (`requirements.txt` with `ci/constraints.txt`, keyed by Python, those files and the commit libcuflynx's branch points to); every Python package is pinned (`ci/constraints.txt`; refresh it with `pip freeze` in a fresh virtualenv, which also rebuilds the cache); the `setup-check` job installs everything fresh and compares it with the cached setup (`ci/setup_check.sh`): a Python package that differs fails, an apt package that differs (an Ubuntu update to a system library) is a warning; failures of versions not reviewed yet are warnings (`tools/ci_reviewed_failures.py`, over the V&V, PhLynx -> CUFLynx pipeline and CUFLynx archive tests). On `main`, the site is assembled and deployed to GitHub Pages (enable Pages with source "GitHub Actions" in the repository settings). The same `make` targets run locally.

## Releases

libcuflynx gets its modules from a release of this library: each libcuflynx release pins one release
tag and downloads that release's asset on first use (a user may point `module_library_dirs` at a
checkout instead).

- **Tags** are calendar tags `vYYYY.MM.N` on `main` (`v2026.11.0`, then `v2026.11.1`, ...; N restarts
  at 0 each month). Finbar tags: when libcuflynx needs the modules on `main`, or when a module PR lands
  that users should get. Tag a commit whose CI passed: `git tag v2026.11.0 <commit> && git push origin v2026.11.0`.
- **The asset.** The tag starts `.github/workflows/release.yml`, which checks the tag is on `main`, runs
  `tests/test_release.py` and `tests/test_structure.py`, builds `physiome-modules-<tag>.tar.gz` and its
  `.sha256` (`python -m physiome_modules_testing.release asset <tag>`), and publishes them as the GitHub release. The
  asset is `modules/` without the test specs (`*_tests.yaml`, `*_verification_config.json`), reports,
  figures, risk analyses, proposed citations and Markdown, plus `manifests/`, `LICENSE` and
  `physiome_modules_release.json` (tag, commit, the libcuflynx it needs and every file's sha256), under one
  directory `physiome-modules-<tag>/`. Until a libcuflynx release fetches that name, each release also
  publishes the same files as `cam-modules-<tag>.tar.gz` (under `cam-modules-<tag>/`, with
  `cam_release.json`), the asset earlier libcuflynx releases fetch. The same commit always builds the same bytes, so the sha256 libcuflynx pins can
  be checked by rebuilding. A manual run of the workflow (`workflow_dispatch`) builds the asset of a
  branch as a workflow artifact without publishing it.
- **The libcuflynx it needs.** `[tool.physiome_modules_testing.release] libcuflynx` in `pyproject.toml` (e.g.
  `">=1.0.0"`) goes into the release file, and libcuflynx refuses a release that needs a newer one.
  Raise it in the PR that makes the library depend on a newer libcuflynx (a new config key, a format
  change), to the first libcuflynx release that has it.
- **Renames.** `modules/renames.json` lists every (module_type, module_subtype) the library no longer has
  (circulatory_autogen's built-in modules and versions renamed since) and the version that replaces it,
  from `physiome_modules_testing.library.legacy_renames()`. libcuflynx reads it to name the replacement of an old
  name. Rewrite it with `python -m physiome_modules_testing.release renames` whenever a rename is added
  (`tests/test_release.py` fails until it is in step). Built-ins whose maths the library's version of
  the same name has changed since map to versions that keep the built-in's maths
  (`library.BUILTIN_SAME_MATHS`, e.g. `SN_soma nn` -> `soma sympathetic_monolithic_OLD`), so a model
  that names a built-in gives the same results after renaming alone.
- **Names libcuflynx writes itself** (`FV1D_vessel` vp/pv/vv/nn, `FV1D_solver` nn, `FV1D_volume_sum` nn,
  the module_type `coupler`) must stay: `tests/test_release.py` checks them.

## Importing from libcuflynx

`tools/import_from_libcuflynx.py --ca-dir ../circulatory_autogen` copies modules from a libcuflynx checkout into the pre-versions per-module layout and extracts each module's units; `tools/restructure_modules.py` then moves such a tree into versions and parameterisations (then called instances; driven by `tools/restructure_map.yaml`). It seeds parameter values from libcuflynx's example models. It never overwrites a module's test spec, and it only overwrites the parameters with `--reseed-parameters`.
