"""
The PhLynx -> CUFLynx pipeline for module versions: can each version be built in PhLynx from this
library, exported as PhLynx's CUFLynx .omex, imported into CUFLynx and simulated there, and
does CUFLynx's run reproduce the model libcuflynx builds from the same test network?

Two bridges, each running the real application code from a checkout:
  physiome_modules_testing/bridges/phlynx/export_omex.mjs    PhLynx's JS under node + jsdom (PHLYNX_DIR; jsdom
                                                 installed next to it, or JSDOM_DIR)
  physiome_modules_testing/bridges/cuflynx/simulate_omex.py  a released CUFLynx binary (CUFLYNX_BIN, default
                                         ~/software/CUFLynx; CI downloads the latest Ubuntu
                                         release) driven over its HTTP API

A module_type's versions are exported in one node run and simulated in one CUFLynx run
(run_versions), and the per-version results feed the three tests (phlynx_export_test,
cuflynx_simulate_test, phlynx_equivalence_test), recorded in each version's results/.
"""
import glob
import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

from physiome_modules_testing import harness, module_array
from physiome_modules_testing import paths

# shipped with the package (package data), so they work from an installed physiome_modules_testing too
BRIDGES_DIR = os.path.join(paths.PACKAGE_DIR, 'bridges')
PHLYNX_BRIDGE_DIR = os.path.join(BRIDGES_DIR, 'phlynx')
PHLYNX_BRIDGE = os.path.join(PHLYNX_BRIDGE_DIR, 'export_omex.mjs')
CUFLYNX_BRIDGE = os.path.join(BRIDGES_DIR, 'cuflynx', 'simulate_omex.py')


class PipelineUnavailable(Exception):
    '''PhLynx or CUFLynx (or node) isn't available here: the tests skip, they don't fail.'''


def phlynx_dir():
    d = os.path.abspath(os.environ.get('PHLYNX_DIR') or os.path.join(os.path.dirname(paths.roots().repo_root), 'phlynx'))
    if not os.path.isfile(os.path.join(d, 'src', 'utils', 'cellml.js')):
        raise PipelineUnavailable(f'no PhLynx checkout at {d} (set PHLYNX_DIR)')
    if not os.path.isdir(os.path.join(d, 'node_modules', 'libcellml.js')):
        raise PipelineUnavailable(f'PhLynx at {d} has no node_modules (run yarn install there)')
    return d


def cuflynx_bin():
    b = os.environ.get('CUFLYNX_BIN') or os.path.expanduser('~/software/CUFLynx')
    if not os.access(b, os.X_OK):
        raise PipelineUnavailable(f'no CUFLynx binary at {b} (set CUFLYNX_BIN)')
    return b


def library_files():
    '''Every version's CellML, units and config: a harness can use neighbours from other module_types.'''
    cellml, units, configs = [], [], []
    from physiome_modules_testing.library import all_versions
    for v in all_versions(include_libraries=True):
        cellml += [p for p in [v.cellml_path] if os.path.isfile(p)]
        units += [p for p in [v.units_path] if os.path.isfile(p)]
        configs.append(v.config_path)
    return {'cellml': cellml, 'units': units, 'configs': configs}


def component_job(component, work_dir):
    '''The version's test network (harness) as a PhLynx instance array plus its parameters.'''
    prefix = component.id
    res = os.path.join(work_dir, 'resources', component.id)
    harness._write_resources(component, res, prefix, {})
    records = module_array.read_records(module_array.find(res, prefix))
    # inp/out space-separated, as PhLynx's instance-array importer gives them
    instances = [{'name': r['name'], 'module_type': r['module_type'], 'module_subtype': r['module_subtype'],
                  'inp_instances': ' '.join(r.get('inp_instances', [])),
                  'out_instances': ' '.join(r.get('out_instances', []))} for r in records]
    # PhLynx takes parameters as CSV rows, not libcuflynx's nested JSON: the network's parameters file is
    # flattened at this boundary into rows named as the model names them (<var>_<instance>, a global bare),
    # which PhLynx main matches to instances and PhLynx #858 still reads beside its <instance>/<var>
    params = phlynx_parameter_rows(os.path.join(res, f'{prefix}_parameters.json'))
    params += _neighbour_parameters(records, {p['variable_name'] for p in params})
    spec = component.spec
    extra = [harness.output_name(o) for o in (spec.get('outputs') or [])]
    return {'id': component.id, 'instances': instances, 'parameters': params, 'extra_outputs': extra,
            'sim_time': float(spec.get('sim_time', 1.0)), 'dt': float(spec.get('dt', 0.01)),
            'resources': res, 'prefix': prefix}


def phlynx_parameter_rows(path):
    '''The parameters file ``path`` (libcuflynx's nested JSON) as the CSV rows PhLynx reads:
    [{variable_name, units, value, data_reference}], named as the model names them (<var>_<instance>,
    <var>_<instance>__<sub> in a supermodule instance, a global bare).'''
    from libcuflynx.utilities import parameters_file as pf
    return [dict({k: r.get(k, '') for k in ('variable_name', 'units', 'value', 'data_reference')},
                 variable_name=harness.libcuflynx_model_name(r['variable_name']))
            for r in pf.read_parameter_rows(path)]


def _neighbour_parameters(records, have):
    '''
    The harness neighbours' parameterisations' parameters, named as libcuflynx names them ({var}_{name};
    globals unsuffixed). libcuflynx reads a neighbour's values from its parameterisation in the library;
    PhLynx only gets the parameters it is given, so without these a neighbour's constants are
    empty (e.g. i_CaL's V_den_c, and its computed c_init divides by zero in CUFLynx).
    Names already in ``have`` (the version's own rows and the harness's) win.
    '''
    from physiome_modules_testing.library import load_version
    rows = []
    for r in records:
        if r['name'] == harness.VESSEL:
            continue
        try:
            version = load_version(r['module_type'], r['module_subtype'])
        except (OSError, ValueError):
            continue
        for p in version.parameterisation(module_array.parameterisation_of(r)).parameters():
            name = p.variable_name if p.is_global else f'{p.variable_name}_{r["name"]}'
            if name in have or p.is_todo:
                continue
            rows.append({'variable_name': name, 'units': p.units, 'value': str(p.value),
                         'data_reference': p.data_reference or ''})
            have.add(name)
    return rows


def _node():
    node = shutil.which('node')
    if not node:
        raise PipelineUnavailable('node is not installed (PhLynx bridge needs node >= 22.15)')
    return node


def export(jobs, work_dir, library=None):
    '''Runs the PhLynx bridge once per job; returns {id: report} and writes <work_dir>/<id>.omex.'''
    pdir = phlynx_dir()
    node = _node()
    reports = {}
    lib = library or library_files()
    for job in jobs:
        job_path = os.path.join(work_dir, f'{job["id"]}.phlynx_job.json')
        omex = os.path.join(work_dir, f'{job["id"]}.omex')
        with open(job_path, 'w') as f:
            json.dump(dict(lib, **{k: job[k] for k in ('instances', 'parameters', 'sim_time', 'dt')}), f)
        p = subprocess.run([node, PHLYNX_BRIDGE, job_path, omex], capture_output=True, text=True,
                           env=dict(os.environ, PHLYNX_DIR=pdir), timeout=600)
        if p.returncode == 3:
            raise PipelineUnavailable(p.stderr.strip()[:500])
        try:
            rep = json.loads(p.stdout.strip().splitlines()[-1])
        except (ValueError, IndexError):
            rep = {'ok': False, 'stage': 'bridge', 'error': (p.stderr or p.stdout)[-3000:]}
        rep['omex'] = omex if rep.get('ok') else None
        reports[job['id']] = rep
    return reports


def simulate(jobs, reports, work_dir, solver_info=None):
    '''Runs the CUFLynx bridge on every exported .omex; returns {id: result}.'''
    binary = cuflynx_bin()
    models = [{'id': j['id'], 'omex': reports[j['id']]['omex'], 'sim_time': j['sim_time'], 'dt': j['dt'],
               'extra_outputs': j.get('extra_outputs') or [],
               'out': os.path.join(work_dir, f'{j["id"]}.cuflynx.json')}
              for j in jobs if reports.get(j['id'], {}).get('omex')]
    if not models:
        return {}
    job_path = os.path.join(work_dir, 'cuflynx_job.json')
    with open(job_path, 'w') as f:
        json.dump({'models': models, 'solver_info': solver_info or SOLVER_INFO}, f)
    p = subprocess.run([sys.executable, CUFLYNX_BRIDGE, job_path], capture_output=True, text=True,
                       env=dict(os.environ, CUFLYNX_BIN=binary), timeout=3600, cwd=work_dir)
    if p.returncode == 3:
        raise PipelineUnavailable(p.stderr.strip()[:500])
    out = {}
    for m in models:
        try:
            with open(m['out']) as f:
                out[m['id']] = json.load(f)
        except (OSError, ValueError):
            out[m['id']] = {'ok': False, 'stage': 'bridge', 'error': (p.stderr or p.stdout)[-3000:]}
    return out


def match_outputs(cuflynx_outputs, lib_outputs):
    '''
    Pairs CUFLynx's outputs (the PhLynx model's names, 'component/variable') with libcuflynx's
    ('vessel/variable'): PhLynx names a node's component after the instance, so the pair is the
    same instance and variable when the component name contains the vessel name.
    '''
    pairs = {}
    for name in cuflynx_outputs:
        comp, _, var = name.rpartition('/')
        cands = [k for k in lib_outputs if k.split('/', 1)[-1] == var
                 and (comp == k.split('/', 1)[0] or comp.startswith(k.split('/', 1)[0] + '_')
                      or comp.endswith('_' + k.split('/', 1)[0]))]
        if len(cands) == 1:
            pairs[name] = cands[0]
    return pairs


def compare(cf, lib_t, lib_outputs, tol):
    '''
    Normalised max differences between CUFLynx's run and libcuflynx's on the shared outputs, at
    the output times both runs have (the two apps log at different intervals; interpolating a
    coarse log through a fast transient would invent differences).
    '''
    t = np.asarray(cf.get('time') or [], dtype=float)
    lib_t = np.asarray(lib_t, dtype=float)
    pairs = match_outputs(cf.get('outputs') or {}, lib_outputs)
    # indices of common times
    j = np.searchsorted(lib_t, t)
    j = np.clip(j, 0, max(len(lib_t) - 1, 0))
    common = np.abs(lib_t[j] - t) <= 1e-9 * max(1.0, float(np.max(np.abs(t))) if t.size else 1.0) if lib_t.size else np.zeros(t.shape, bool)
    ci_idx, li_idx = np.nonzero(common)[0], j[common]
    rows = []
    for c_name, l_name in pairs.items():
        c = np.asarray(cf['outputs'][c_name], dtype=float).ravel()
        if c.size == 1 and t.size > 1:   # CUFLynx returns a constant output as one value
            c = np.full(t.shape, c[0])
        l_vals = np.asarray(lib_outputs[l_name], dtype=float).ravel()
        if c.size != t.size or l_vals.size != lib_t.size or len(ci_idx) < 2:
            continue
        cv, lv = c[ci_idx], l_vals[li_idx]
        # scaled by the whole run, not only the shared times: when the logs share few times
        # (e.g. only the start and end, where a rate is ~0) those alone make a tiny scale
        scale = max(float(np.max(np.abs(l_vals))), float(np.ptp(l_vals)), 1e-300)
        d = float(np.max(np.abs(cv - lv)) / scale)
        rows.append({'cuflynx': c_name, 'libcuflynx': l_name, 'difference': d, 'ok': d <= tol,
                     'common_times': int(len(ci_idx))})
    unmatched = sorted(set(cf.get('outputs') or {}) - set(pairs))
    return rows, unmatched


def archive_path(version):
    '''Where a version's PhLynx export (the .omex PhLynx sends to CUFLynx) is kept, with its other
    generated results: results/<module_type>_<version>_phlynx.omex. Its report links it ("Open in PhLynx").'''
    return os.path.join(version.results_dir, f'{version.stem}_phlynx.omex')


def keep_archives(components, reports):
    '''Copies each version's exported .omex (reports from export) to its archive_path, and removes
    the kept one of a version whose export failed, so the report never links a stale archive.'''
    for c in components:
        omex = (reports.get(c.id) or {}).get('omex')
        path = archive_path(c)
        if omex and os.path.isfile(omex):
            os.makedirs(os.path.dirname(path), exist_ok=True)
            shutil.copyfile(omex, path)
        elif os.path.isfile(path):
            os.remove(path)


def run_versions(name, components, solver_info=None, keep_dir=None):
    '''Exports and simulates the given versions (e.g. every version of a module_type); returns
    {version id: result} and keeps it in <work dir>/phlynx_pipeline.json, and each version's export
    at its archive_path.'''
    work_dir = keep_dir or tempfile.mkdtemp(prefix=f'cam_phlynx_{name}_')
    os.makedirs(work_dir, exist_ok=True)
    jobs, results = [], {}
    for c in components:
        if _cpp(c) or c.is_supermodule:
            continue
        try:
            jobs.append(component_job(c, work_dir))
        except Exception as e:  # noqa: BLE001 - e.g. parameters still TODO
            results[c.id] = {'export': {'ok': False, 'stage': 'job', 'error': f'{type(e).__name__}: {e}'}}
    reports = export(jobs, work_dir)
    keep_archives([c for c in components if not (_cpp(c) or c.is_supermodule)], reports)
    sims = simulate(jobs, reports, work_dir, solver_info)
    for j in jobs:
        results[j['id']] = {'export': reports.get(j['id']), 'cuflynx': sims.get(j['id']), 'job': {
            k: j[k] for k in ('instances', 'sim_time', 'dt')}}
    with open(os.path.join(work_dir, 'phlynx_pipeline.json'), 'w') as f:
        json.dump(results, f, default=float)
    return results


# ---- the three pipeline checks, recorded like the other tests (<version>/results/<test>.json) ----

PIPELINE_TESTS = ['phlynx_export_test', 'cuflynx_simulate_test', 'phlynx_equivalence_test']
EQUIVALENCE_TOL = 1e-6
SOLVER_INFO = {'rtol': 1e-10, 'atol': 1e-12}


CPP_REASON = ('C++ coupling component (module_format cpp, or external_api over named pipes, e.g. the 1D solver\'s '
              'FV1D_vessel and FV1D_solver): PhLynx builds CellML models only, so it has no PhLynx/CUFLynx form')


EXTERNAL_REASON = ('external Python model (module_format external_api, api transport python, e.g. a FEniCS model): '
                   'PhLynx builds CellML models only, '
                   'so it has no PhLynx/CUFLynx form')


DELAY_REASON = ('delayed variables (delay_info in the module config): libcuflynx builds them only as C++, and '
                'PhLynx builds CellML models only, so it has no PhLynx/CUFLynx form')


def _cpp(component):
    """Not a CellML component (a C++ 1D-solver marker, an external model or one with delayed variables):
    PhLynx can't build it."""
    from physiome_modules_testing import checks
    return checks.is_non_cellml(component)


def pipeline_reason(component):
    """Why the PhLynx/CUFLynx pipeline tests do not apply to a non-CellML component."""
    from physiome_modules_testing import checks
    if checks.has_delay(component):
        return DELAY_REASON
    return EXTERNAL_REASON if checks.is_external_api(component) else CPP_REASON


# PhLynx (src/) has no notion of a supermodule: its configs are CellML modules, so a version of
# module_format "supermodule" cannot be built there. Recorded as a failure (each supermodule
# version lists it under expected_failures), not as N/A: it is a PhLynx limitation, not a test
# that doesn't apply.
NO_SUPERMODULE_SUPPORT = ('PhLynx has no supermodule support: it builds models from CellML module configs only, and a '
                          'module_format "supermodule" entry (submodules expanded by libcuflynx) has no PhLynx form')


def export_check(component, res):
    from physiome_modules_testing.checks import FAILED, NOT_APPLICABLE, PASSED, Result
    if _cpp(component):
        return Result('phlynx_export_test', NOT_APPLICABLE, pipeline_reason(component))
    if component.is_supermodule:
        return Result('phlynx_export_test', FAILED, NO_SUPERMODULE_SUPPORT,
                      details=[f'submodules: {", ".join(component.submodule_names)}'])
    rep = (res or {}).get('export') or {}
    problems = []
    if not rep.get('ok'):
        problems.append(f'PhLynx failed at "{rep.get("stage")}": {(rep.get("error") or "").splitlines()[0:3]}')
    if rep.get('missing_modules'):
        problems.append(f'modules PhLynx could not find: {rep["missing_modules"]}')
    if rep.get('stub_modules'):
        problems.append(f'modules with no math in PhLynx: {rep["stub_modules"]}')
    if rep.get('ok') and rep.get('edges') != rep.get('expected_edges'):
        problems.append(f'PhLynx made {rep.get("edges")} of the {rep.get("expected_edges")} connections')
    problems += [f'refused: {w}' for w in rep.get('refused_edges') or []]
    problems += [f'unsupported: {w}' for w in rep.get('multiport_warnings') or []]
    metrics = {k: rep.get(k) for k in ('nodes', 'edges', 'expected_edges', 'parameters_applied', 'configs_loaded',
                                        'omex_members', 'flattened_bytes')}
    if problems:
        return Result('phlynx_export_test', FAILED, problems[0], metrics, details=problems[1:] + (rep.get('warnings') or [])[:20])
    return Result('phlynx_export_test', PASSED,
                  f'built in PhLynx ({rep.get("nodes")} nodes, all {rep.get("edges")} connections) and exported as '
                  f'the .omex PhLynx sends to CUFLynx', metrics)


def simulate_check(component, res):
    from physiome_modules_testing.checks import FAILED, NOT_APPLICABLE, PASSED, SKIPPED, Result
    if _cpp(component):
        return Result('cuflynx_simulate_test', NOT_APPLICABLE, pipeline_reason(component))
    if component.is_supermodule:
        return Result('cuflynx_simulate_test', SKIPPED, 'no .omex: the PhLynx export failed (PhLynx has no supermodule support)')
    if not ((res or {}).get('export') or {}).get('ok'):
        return Result('cuflynx_simulate_test', SKIPPED, 'no .omex: the PhLynx export failed')
    cf = (res or {}).get('cuflynx') or {}
    metrics = {k: cf.get(k) for k in ('n_points', 'cuflynx_version', 'import_warnings')}
    metrics['outputs'] = sorted(cf.get('outputs') or {})
    if not cf.get('ok'):
        return Result('cuflynx_simulate_test', FAILED,
                      f'CUFLynx failed at "{cf.get("stage")}": {(cf.get("error") or "")[:500]}', metrics)
    bad = [k for k, v in cf['outputs'].items() if not np.all(np.isfinite(np.asarray(v, dtype=float)))]
    if not cf['outputs']:
        return Result('cuflynx_simulate_test', FAILED, 'CUFLynx ran the model but returned no outputs '
                      '(no states, and none of the component\'s outputs resolved)', metrics)
    if bad:
        return Result('cuflynx_simulate_test', FAILED, f'non-finite outputs in CUFLynx: {bad[:10]}', metrics)
    return Result('cuflynx_simulate_test', PASSED,
                  f'imported into CUFLynx {cf.get("cuflynx_version")} and simulated '
                  f'({cf.get("n_points")} points, {len(cf["outputs"])} outputs finite)', metrics)


def equivalence_check(component, res, work_dir):
    '''CUFLynx's run of the PhLynx-built model against libcuflynx's model of the same test network.'''
    from physiome_modules_testing import system as systems
    from physiome_modules_testing.checks import FAILED, NOT_APPLICABLE, PASSED, SKIPPED, Result
    if _cpp(component):
        return Result('phlynx_equivalence_test', NOT_APPLICABLE, pipeline_reason(component))
    if component.is_supermodule:
        return Result('phlynx_equivalence_test', SKIPPED, 'no CUFLynx run to compare (PhLynx has no supermodule support)')
    cf = (res or {}).get('cuflynx') or {}
    if not cf.get('ok'):
        return Result('phlynx_equivalence_test', SKIPPED, 'no CUFLynx run to compare')
    spec = dict(component.spec, pre_time=0.0)
    wanted = [harness.output_name(o) for o in (component.spec.get('outputs') or [])]
    try:
        path = harness.generate(component, work_dir)
        lib_t, lib = systems.simulate(path, spec, SOLVER_INFO)
        if any(w not in lib for w in wanted):
            # the listing misses some variables (e.g. an algebraic-only model); ask for them by name
            lib_t, extra = systems.simulate(path, spec, SOLVER_INFO, names=wanted)
            lib = {**extra, **lib}
    except harness.GenerationFailed as e:
        # the reference is missing: a failure the version's expected_failures can name
        first = next((l for l in str(e).splitlines() if l.strip()), '')
        return Result('phlynx_equivalence_test', FAILED, f'libcuflynx could not generate the reference model: {first[:300]}')
    rows, unmatched = compare(cf, lib_t, lib, EQUIVALENCE_TOL)
    bad = [r for r in rows if not r['ok']]
    worst = max(rows, key=lambda r: r['difference']) if rows else None
    metrics = {'compared': len(rows), 'unmatched': unmatched, 'tol': EQUIVALENCE_TOL, 'worst': worst,
               'rows': sorted(rows, key=lambda r: -r['difference'])}
    if not rows:
        return Result('phlynx_equivalence_test', FAILED,
                      f'no CUFLynx output could be matched to libcuflynx\'s ({unmatched[:10]})', metrics)
    if bad:
        return Result('phlynx_equivalence_test', FAILED,
                      f'{len(bad)} of {len(rows)} outputs differ from libcuflynx\'s model beyond {EQUIVALENCE_TOL}',
                      metrics, details=[f"{r['cuflynx']} vs {r['libcuflynx']}: {r['difference']:.3g}" for r in bad[:20]])
    return Result('phlynx_equivalence_test', PASSED,
                  f'all {len(rows)} compared outputs match libcuflynx\'s model (worst {worst["cuflynx"]} '
                  f'{worst["difference"]:.1e} <= {EQUIVALENCE_TOL})', metrics)
