"""
The module library on disk: module_types, their versions and each version's parameterisations.

Layout (modules/README.md and modules/directory_schema.json describe it in full):

    modules/<category path>/<module_type>/
        <module_type>.html                          report across the versions (generated)
        versions/<version>/                         version == the config entry's module_subtype
            <module_type>_<version>_modules.cellml
            <module_type>_<version>_modules_config.json   one entry; "default_parameterisation"
            <module_type>_<version>_units.cellml
            <module_type>_<version>_verification_config.json   what the checks run
            <module_type>_<version>_tests.yaml            review and record-keeping
            <module_type>_<version>_references.bib        (+ _references_proposed.bib)
            <module_type>_<version>.html                  version report (generated)
            risk/  plots/  results/                       (plots, results generated)
            parameterisations/<p>/                        p == obs_data_name (a parameterisation)
                <p>_parameters.json                       nested values (libcuflynx parameters_file): own
                                                          variables at the top, globals under "global", a
                                                          supermodule's instances nested; leaves {value,
                                                          units, data_reference, sourced}
                <p>_obs_data.json                         optional: calibration data (data_items) and
                                                          held-out data (prediction_items with a value)
                <p>_params_for_id.json                    optional
                <p>_calibrated_parameters.json            a calibration's result, committed with
                <p>_calibration.json                      python -m physiome_modules_testing.calibrate keep

A module_type directory is any directory under modules/ with a versions/ subdirectory. A module_type
may contain the module_types that only exist within it (nested module_types: its other
subdirectories with versions/, e.g. cell/neuron/soma), which may nest again. Every
other directory above a module_type is a category. A module_type's category is the category path
above its outermost enclosing module_type ("cell" for soma; "" for heart and its nested
module_types, which sit directly under modules/). System models live in system_models/.
"""
import copy
import csv
import functools
import json
import os
import re
from dataclasses import dataclass, field

import yaml

from physiome_modules_testing import paths

# The repo root, its modules/ (the primary library), system_models/ and reviews/ come from
# physiome_modules_testing.paths (configurable: PHYSIOME_MODULES_REPO_ROOT, [tool.physiome_modules_testing], --pm-root), read when used:
# library.MODULES_DIR etc. still work as attributes. reviews/ holds reviews shared by several
# versions (a whole pre-versions module's review): tests.yaml's review: reviews/<name>_review.yaml
# points to one copy.
_ROOT_ATTRIBUTES = {'REPO_ROOT': 'repo_root', 'MODULES_DIR': 'modules_dir',
                    'SYSTEM_MODELS_DIR': 'system_models_dir', 'REVIEWS_DIR': 'reviews_dir'}


def __getattr__(name):
    if name in _ROOT_ATTRIBUTES:
        return getattr(paths.roots(), _ROOT_ATTRIBUTES[name])
    raise AttributeError(f'module {__name__!r} has no attribute {name!r}')


VERSIONS, PARAMETERISATIONS, DEFAULT_PARAMETERISATION = 'versions', 'parameterisations', 'default'
DEFAULT_KEY = 'default_parameterisation'
SOURCE_FIGURES = 'source_figures'              # parameterisation dir: screenshots of the data's publication figures
SOURCE_FIGURES_INDEX = 'source_figures.json'
FIGURES = 'figures'                            # version dir: figures of the module (diagrams, schematics)
FIGURE_PATTERN = r'^[A-Za-z0-9][A-Za-z0-9_.-]*\.(svg|png|jpg|jpeg)$'
SOURCE_FIGURE_KEYS = {'required': ['file', 'source'], 'optional': ['caption', 'items']}   # its entries' keys
# directories under modules/ that are not categories or module_types (another session's work in
# the old layout, until it is moved)
UNMIGRATED = ('poiseuille_transport', 'system')
GENERATED_DIRS = ('plots', 'results')
# a supermodule's globals when its spec doesn't list supermodule.globals
SUPERMODULE_DEFAULT_GLOBALS = ('T', 'rho', 'l_eff')


def deep_merge(base, override):
    out = copy.deepcopy(base)
    for key, value in (override or {}).items():
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = deep_merge(out[key], value)
        else:
            out[key] = copy.deepcopy(value)
    return out


def safe_id(text):
    '''A filesystem/URL-safe id, e.g. for work directories and HTML anchors.'''
    return re.sub(r'[^A-Za-z0-9_.-]+', '_', text)


# ----------------------------------------------------------------------------------------------
# discovery
# ----------------------------------------------------------------------------------------------

@functools.lru_cache(maxsize=None)
def _discover_library(modules_dir):
    '''(module_type name -> directory, module_type name -> enclosing module_type name or None), for
    every <modules_dir>/**/<name>/ that has versions/, nested module_types included.'''
    found, parents = {}, {}
    if not os.path.isdir(modules_dir):
        return found, parents
    enclosing = {modules_dir: None}     # directory -> the module_type it is in (None: none)
    for root, dirs, files in os.walk(modules_dir):
        rel = os.path.relpath(root, modules_dir)
        if rel != '.' and rel.split(os.sep)[0] in UNMIGRATED:
            dirs[:] = []
            continue
        inside = enclosing[root]
        if VERSIONS in dirs:
            name = os.path.basename(root)
            if name in found:
                raise ValueError(f'two module_types are called {name}: {found[name]} and {root}')
            found[name], parents[name] = root, inside
            inside = name
            # the other subdirectories of a module_type are nested module_types (or stray directories)
            dirs[:] = [d for d in dirs if d != VERSIONS]
        dirs[:] = sorted(d for d in dirs if not d.startswith(('.', '__')) and d not in GENERATED_DIRS)
        for d in dirs:
            enclosing[os.path.join(root, d)] = inside
    return found, parents


def library_dirs():
    '''Every module library, primary (this repo's modules/) first, then the extra ones
    (physiome_modules_testing.paths): what libcuflynx gets as module_library_dirs.'''
    return paths.roots().library_dirs


def _discover(include_libraries=True):
    '''_discover_library for the primary library, or (include_libraries) for every library merged:
    a module_type name found in several libraries resolves to the first (its versions are looked up in
    each, see module_type_dirs).'''
    dirs = library_dirs()
    if not include_libraries:
        return _discover_library(dirs[0])
    found, parents = {}, {}
    for d in dirs:
        f, p = _discover_library(d)
        for name, path in f.items():
            if name not in found:
                found[name], parents[name] = path, p[name]
    return found, parents


def clear_caches():
    '''Forget discovered module_types (after physiome_modules_testing.paths.configure, or files moved).'''
    _discover_library.cache_clear()
    _load_version_cached.cache_clear()
    legacy_renames.cache_clear()


def _module_type_dirs():
    '''module_type name -> directory, for every module_type of every library (primary first).'''
    return _discover()[0]


def module_type_dirs(name):
    '''Every directory of a module_type, one per library that has it (primary first).'''
    out = [_discover_library(d)[0].get(name) for d in library_dirs()]
    return [d for d in out if d]


def library_of(path):
    '''The library (modules/ directory) a path is in; the primary library for a path in none.'''
    p = os.path.realpath(path)
    for d in library_dirs():
        r = os.path.realpath(d)
        if p == r or p.startswith(r + os.sep):
            return d
    return library_dirs()[0]


def module_type_names(include_libraries=False):
    '''Every module_type of the primary library (nested ones included), or of every library
    (include_libraries), in case-insensitive order.'''
    return sorted(_discover(include_libraries)[0], key=str.lower)


# the old name: a "module" is now a module_type
module_names = module_type_names


def module_type_dir(name):
    return _module_type_dirs().get(name) or os.path.join(library_dirs()[0], name)


module_dir = module_type_dir


def parent_of(name):
    '''The module_type a nested module_type sits in (e.g. "neuron" for soma), or None.'''
    return _discover()[1].get(name)


def ancestors_of(name):
    '''The enclosing module_types, innermost first (e.g. ["neuron"] for soma).'''
    out, p = [], parent_of(name)
    while p is not None:
        out.append(p)
        p = parent_of(p)
    return out


def nested_in(name):
    '''The module_types directly nested in a module_type.'''
    return sorted((n for n, p in _discover()[1].items() if p == name), key=str.lower)


def module_relpath(name):
    '''The module_type directory relative to its library's modules/, e.g. "cell/neuron/soma".'''
    d = module_type_dir(name)
    return os.path.relpath(d, library_of(d)).replace(os.sep, '/')


def category_of(name):
    '''The category path of a module_type: the categories above its outermost enclosing module_type,
    e.g. "cell" for neuron and soma, "vessels/compartments" for simple, and "" for
    heart (directly under modules/) and the module_types nested in it.'''
    outer = (ancestors_of(name) or [name])[-1]
    d = module_type_dir(outer)
    rel = os.path.relpath(os.path.dirname(d), library_of(d)).replace(os.sep, '/')
    return '' if rel == '.' else rel


def group_of(name):
    '''Where a module_type is listed in the reports: its category, or for a module_type directly under
    modules/ (and those nested in it) the outermost module_type's name, e.g. "heart".'''
    return category_of(name) or module_relpath(name).split('/')[0]


def categories():
    '''Every category path (with its parents), sorted.'''
    out = set()
    for name in module_type_names():
        cat = category_of(name)
        if not cat:
            continue
        parts = cat.split('/')
        for i in range(1, len(parts) + 1):
            out.add('/'.join(parts[:i]))
    return sorted(out)


def matches_selector(name, selector):
    '''--module selector: a module_type name (which selects it and the module_types nested in it), or
    a path under modules/ (a prefix) such as "cell", "cell/neuron" or "heart".'''
    sel = selector.strip('/')
    if sel == name or sel in ancestors_of(name):
        return True
    rel = module_relpath(name)
    return rel == sel or rel.startswith(sel + '/')


def select_module_types(selectors, include_libraries=False):
    names = module_type_names(include_libraries)
    if not selectors:
        return names
    return [n for n in names if any(matches_selector(n, s) for s in selectors)]


# ----------------------------------------------------------------------------------------------
# config formats
# ----------------------------------------------------------------------------------------------

# Config files use PhLynx's key names (module_type, module_subtype, component_file, component_type),
# as libcuflynx does. Code here works on entries in internal names (PHLYNX_KEYS: vessel_type, BC_type,
# module_file, and module_type for the CellML component); config_format tells the two apart by the
# other keys, never by module_type, which means different things in each.
PHLYNX_KEYS = {'module_type': 'vessel_type', 'module_subtype': 'BC_type',
               'component_file': 'module_file', 'component_type': 'module_type'}
LIBCUFLYNX_KEYS = ('vessel_type', 'BC_type', 'module_file', 'module_type')


def is_supermodule(entry):
    return entry.get('module_format') == 'supermodule'


# Every config entry carries its licence (an SPDX id from LICENCES) and its creators (a list of
# names; empty until given in review). libcuflynx's schema allows extra keys, and both config
# formats carry them unchanged.
LICENCES = {
    'CC0-1.0': 'https://spdx.org/licenses/CC0-1.0.html',
    'CC-BY-4.0': 'https://spdx.org/licenses/CC-BY-4.0.html',
    'CC-BY-3.0': 'https://spdx.org/licenses/CC-BY-3.0.html',  # models taken from the Physiome Model Repository under it
    'MIT': 'https://spdx.org/licenses/MIT.html',
    'Apache-2.0': 'https://spdx.org/licenses/Apache-2.0.html',
    '0BSD': 'https://spdx.org/licenses/0BSD.html',
}
DEFAULT_LICENCE = 'CC0-1.0'
RECORD_KEYS = ('licence', 'creator')
# Every config entry also names the papers its model is built on (2026-10-06): "required_citations", a
# non-empty list of bib keys in the version's references.bib, and "required_citations_uncertain", the
# keys among them that are a best guess still to confirm (left out when there are none). They follow
# "creator". libcuflynx's schema allows them as extra keys, and both config formats carry them.
CITATION_KEYS = ('required_citations', 'required_citations_uncertain')


def with_record_keys(entry, licence=DEFAULT_LICENCE, creator=None):
    '''The entry with "licence" and "creator" (the defaults where missing; existing values kept),
    placed after "default_parameterisation" (or after the subtype key when it has none), other keys in order.'''
    values = {'licence': entry.get('licence', licence),
              'creator': list(entry.get('creator', creator if creator is not None else []))}
    rest = [(k, v) for k, v in entry.items() if k not in RECORD_KEYS]
    keys = [k for k, _ in rest]
    anchor = next((k for k in (DEFAULT_KEY, 'module_subtype') if k in keys), None)
    out = {}
    if anchor is None:
        out.update(values)
    for k, v in rest:
        out[k] = v
        if k == anchor:
            out.update(values)
    return out


def config_format(entry):
    if is_supermodule(entry):
        # a supermodule has no CellML component: only its type/subtype keys tell the style
        return 'libcuflynx' if {'vessel_type', 'BC_type'} & set(entry) else 'phlynx'
    phlynx = {'module_subtype', 'component_file', 'component_type'} & set(entry)
    libcuflynx = {'vessel_type', 'BC_type', 'module_file'} & set(entry)
    if phlynx and libcuflynx:
        raise ValueError(f'config entry mixes PhLynx keys {sorted(phlynx)} with libcuflynx keys {sorted(libcuflynx)}')
    if phlynx:
        missing = set(PHLYNX_KEYS) - set(entry)
        if missing:
            raise ValueError(f'PhLynx-format config entry is missing {sorted(missing)}')
        return 'phlynx'
    missing = set(LIBCUFLYNX_KEYS) - set(entry)
    if missing:
        raise ValueError(f'config entry is missing {sorted(missing)} (neither PhLynx nor libcuflynx format)')
    return 'libcuflynx'


def normalise_config_entry(entry):
    '''A config entry in either format -> libcuflynx's names (other keys unchanged).'''
    if config_format(entry) == 'libcuflynx':
        return dict(entry)
    if is_supermodule(entry):
        out = {k: v for k, v in entry.items() if k not in ('module_type', 'module_subtype')}
        return {'vessel_type': entry['module_type'], 'BC_type': entry['module_subtype'], **out}
    out = {k: v for k, v in entry.items() if k not in PHLYNX_KEYS}
    out.update({internal: entry[k] for k, internal in PHLYNX_KEYS.items()})
    return out


def to_phlynx_entry(entry):
    '''A config entry in either format -> PhLynx's key names, in PhLynx's key order.'''
    e = normalise_config_entry(entry)
    head = {'module_type': e['vessel_type'], 'module_subtype': e['BC_type'], 'module_format': e.get('module_format'),
            'component_file': e['module_file'], 'component_type': e['module_type']}
    if head['module_format'] is None:
        del head['module_format']
    return {**head, **{k: v for k, v in e.items() if k not in LIBCUFLYNX_KEYS and k != 'module_format'}}


def entry_from_file(entry, path):
    '''A config entry read from ``path`` -> internal names. An entry in libcuflynx's older keys
    (vessel_type, BC_type, module_file) is refused, as libcuflynx refuses it.'''
    if config_format(entry) == 'libcuflynx':
        raise ValueError(f'{path}: config entry uses the older keys vessel_type/BC_type/module_file; '
                         f'convert it once with: cuflynx-upgrade module-config {path}')
    return normalise_config_entry(entry)


def read_config(path):
    with open(path) as f:
        return [entry_from_file(e, path) for e in json.load(f)]


# ----------------------------------------------------------------------------------------------
# parameters
# ----------------------------------------------------------------------------------------------

INSTANCE_COLUMNS = ['variable_name', 'units', 'value', 'data_reference', 'sourced']
# the pre-versions per-module parameters file (tools that import into the old layout still write it)
PARAMETER_COLUMNS = ['vessel_type', 'BC_type', 'variable_name', 'units', 'value', 'kind', 'data_reference',
                     'sourced']

# data_reference text that does not cite a source (assumptions, tuning, placeholders, TODOs)
UNSOURCED_PATTERN = re.compile(
    r'(^$|^none$|^test$|^known$|todo|to_do|to_be|user|defined_by|placeholder|prototype|identified|'
    r'assum|wont_be|not_used|hand.?tuned|tuned|chosen|check|calculated|calc_|from_icu|nonstiff|'
    r'initial_guess|rate_constant|physiome_modules_testing|circulatory_autogen example)', re.I)


def looks_sourced(reference):
    '''Heuristic for seeding the sourced column: does the reference cite a source?'''
    ref = (reference or '').strip()
    if ':' in ref and not ref.lower().startswith('circulatory_autogen'):
        ref = ref.split(':', 1)[1].strip()   # "<CA example model>: <reference>" from the importer
    return not UNSOURCED_PATTERN.search(ref)


@dataclass
class Parameter:
    variable_name: str
    units: str
    value: str
    data_reference: str
    sourced: str = ''
    kind: str = ''                  # from the config's variables_and_units
    proposed: bool = False          # value comes from a review proposal (not in the parameters file yet)
    model_name: str = ''            # its name in a generated model, when known (a supermodule's flattened parameters)
    in_global: bool = False         # under "global" in its parameters file

    @property
    def is_global(self):
        return self.kind == 'global_constant'

    @property
    def is_sourced(self):
        return self.sourced.strip().lower() in ('yes', 'true', '1')

    @property
    def is_todo(self):
        return self.value.strip().upper() == 'TODO'

    @property
    def float_value(self):
        return float(self.value)


def read_parameters(path, kinds=None):
    '''A parameterisation's parameters (nested JSON rooted at the module, read by libcuflynx's
    parameters_file), in file order: a global by its plain name (``in_global``), an own variable by its
    name, a supermodule's instance value by its path (``lv/E_A``). kind from the config's
    variables_and_units, where it has one.'''
    from libcuflynx.utilities import parameters_file as pf
    kinds = kinds or {}
    out = []
    if not os.path.isfile(path):
        return out
    for row in pf.read_parameter_rows(path, kind=pf.MODULE):
        name = row['variable_name']
        in_global = name.startswith(pf.GLOBAL + '/')
        if in_global:
            name = name[len(pf.GLOBAL) + 1:]
        out.append(Parameter(name, row.get('units', ''), row.get('value', ''),
                             row.get('data_reference', ''), row.get('sourced', ''),
                             kinds.get(name, ''), in_global=in_global))
    return out


def write_parameters(path, parameters):
    '''Write ``parameters`` as a parameterisation's parameters file (nested JSON rooted at the module): a
    global (``in_global``, or kind global_constant) under "global", the others at their paths.'''
    from libcuflynx.utilities import parameters_file as pf
    rows = []
    for p in parameters:
        name = p.variable_name
        if (p.in_global or p.is_global) and '/' not in name:
            name = f'{pf.GLOBAL}/{name}'
        row = {'variable_name': name, 'units': p.units, 'value': p.value, 'data_reference': p.data_reference}
        if p.sourced:
            row['sourced'] = p.sourced
        rows.append(row)
    pf.write_parameter_rows(path, rows, pf.MODULE)


# ----------------------------------------------------------------------------------------------
# the version spec: two files
# ----------------------------------------------------------------------------------------------
#
# <module_type>_<version>_verification_config.json holds everything the checks read;
# <module_type>_<version>_tests.yaml holds the review and record-keeping. They are merged into one
# spec (Version.spec); the verification config wins on the keys it owns. module_type and version
# identify the version in both. modules/README.md documents every key.

IDENTITY_KEYS = ('module_type', 'version')
# in this order in the JSON file
VERIFICATION_KEYS = ('time_label', 'sim_time', 'pre_time', 'dt', 'solver', 'solver_info', 'reference_solver_info',
                     'outputs', 'protocol', 'run_parameters', 'run_inputs', 'run_steps', 'rest_check', 'periodic_steady_state', 'harness', 'invariants', 'bc_sweep', 'timestep', 'rhs_reference', 'stability',
                     'parameter_ranges', 'validation', 'supermodule', 'coupled_systems',
                     'reduction_method', 'reduced_from')
TESTS_KEYS = ('reviewed', 'description', 'notes', 'figures', 'skip', 'known_issues', 'expected_failures',
              'calibration_in_supermodule', 'reference_proposals', 'review', 'review_scope')
# readable order of the nested keys the checks know (others follow in their own order)
NESTED_ORDER = {
    'harness': ('module_array', 'parameters'),
    'bc_sweep': ('sweep', 'factors', 'points', 'ranges', 'bounds', 'constraints', 'exclude', 'extra_parameters', 'plot_output', 'rationale'),
    'timestep': ('scheme', 'dts', 'pre_time', 't_end', 'min_order', 'tol', 'cvode_tol', 'roundoff', 'wrapped'),
    'rhs_reference': ('source', 'states', 'parameters', 'observed', 'rtol', 'atol', 'points'),
    'stability': ('supported', 'cvode', 'solve_ivp', 'fixed_step', 'max_step_start', 'min_step', 'time_budget',
                  'max_run_seconds', 'total_time_budget', 't_end', 'tol'),
    'supermodule': ('globals', 'equivalent'),
    'baseline': ('status', 'kind', 'note', 'reason', 'source', 'source_kind', 'source_short', 'data', 'obs_data',
                 'time_column', 'time_offset', 'variables',
                 'parameters', 'parameter_ranges', 'targets', 'z_threshold', 'pre_time', 'sim_time', 'dt', 'metric',
                 'threshold'),
    'calibrate': ('status', 'reason', 'note', 'source', 'source_kind', 'obs_data', 'params_for_id',
                  'prediction_window', 'initial_parameters', 'starts', 'expected_parameters', 'expected_compare',
                  'expected_rtol', 'z_threshold', 'method', 'optimiser_options', 'do_ad', 'metric', 'threshold'),
}


def _ordered(d, order):
    return {**{k: d[k] for k in order if k in d}, **{k: v for k, v in d.items() if k not in order}}


def split_spec(spec):
    '''A merged spec -> (tests.yaml dict, verification_config dict), each in its stable key order.
    A key in neither list stays in tests.yaml (the structure test reports it).'''
    ident = {k: spec[k] for k in IDENTITY_KEYS if k in spec}
    verification = dict(ident)
    for k in VERIFICATION_KEYS:
        if k not in spec:
            continue
        v = copy.deepcopy(spec[k])
        if isinstance(v, dict) and k in NESTED_ORDER:
            v = _ordered(v, NESTED_ORDER[k])
        if k == 'validation' and isinstance(v, dict):
            v = {inst: _ordered({kind: _ordered(blk, NESTED_ORDER.get(kind, ())) if isinstance(blk, dict) else blk
                                 for kind, blk in (kinds or {}).items()}, ('baseline', 'calibrate'))
                 for inst, kinds in v.items()}
        verification[k] = v
    tests = dict(ident)
    tests.update({k: spec[k] for k in TESTS_KEYS if k in spec})
    tests.update({k: v for k, v in spec.items() if k not in tests and k not in verification})
    return tests, verification


def merge_spec(tests, verification):
    return {**(tests or {}), **(verification or {})}


def read_spec_files(vdir, stem):
    '''(tests.yaml dict, verification_config dict) of a version directory ({} where a file is missing).'''
    tests, verification = {}, {}
    tp = os.path.join(vdir, f'{stem}_tests.yaml')
    vp = os.path.join(vdir, f'{stem}_verification_config.json')
    if os.path.isfile(tp):
        with open(tp) as f:
            tests = yaml.safe_load(f) or {}
    if os.path.isfile(vp):
        with open(vp) as f:
            verification = json.load(f)
    return tests, verification


def write_spec(vdir, stem, spec):
    '''Writes a merged spec as <stem>_tests.yaml and <stem>_verification_config.json.'''
    tests, verification = split_spec(spec)
    with open(os.path.join(vdir, f'{stem}_tests.yaml'), 'w') as f:
        yaml.safe_dump(tests, f, sort_keys=False, width=120, default_flow_style=False, allow_unicode=True)
    with open(os.path.join(vdir, f'{stem}_verification_config.json'), 'w') as f:
        f.write(dumps_json(verification) + '\n')


def dumps_json(data, indent=2, width=110):
    '''JSON indented by ``indent``, with lists of scalars (and short all-scalar objects) kept on one
    line when they fit in ``width``: readable, and stable for diffs.'''
    def scalar(x):
        return not isinstance(x, (dict, list))

    def enc(x, level):
        pad, inner = ' ' * (indent * level), ' ' * (indent * (level + 1))
        if isinstance(x, list) and x and all(scalar(i) for i in x):
            one = json.dumps(x, ensure_ascii=False)
            if len(one) + len(inner) <= width:
                return one
        if isinstance(x, dict) and x and all(scalar(i) for i in x.values()):
            one = json.dumps(x, ensure_ascii=False)
            if len(one) + len(inner) <= width:
                return one
        if isinstance(x, list):
            if not x:
                return '[]'
            return '[\n' + ',\n'.join(inner + enc(i, level + 1) for i in x) + '\n' + pad + ']'
        if isinstance(x, dict):
            if not x:
                return '{}'
            return '{\n' + ',\n'.join(f'{inner}{json.dumps(k, ensure_ascii=False)}: {enc(v, level + 1)}'
                                      for k, v in x.items()) + '\n' + pad + '}'
        return json.dumps(x, ensure_ascii=False)
    return enc(data, 0)


def protocol_problems(vdir, verification):
    '''Problems with the obs_data files a verification_config names (relative to the version directory):
    its protocol and every validation.<p>.baseline obs_data must be a file with a protocol_info, and the
    protocol's has one experiment.'''
    problems = []
    refs = [('protocol', verification.get('protocol'))] + [
        (f'validation.{p}.baseline.obs_data', ((kinds or {}).get('baseline') or {}).get('obs_data'))
        for p, kinds in (verification.get('validation') or {}).items() if isinstance(kinds, dict)]
    for key, ref in refs:
        if not ref:
            continue
        path = os.path.join(vdir, ref)
        if not os.path.isfile(path):
            problems.append(f'{key}: {ref} is not a file in the version directory')
            continue
        with open(path) as f:
            info = (json.load(f) or {}).get('protocol_info')
        if not info:
            problems.append(f'{key}: {ref} has no protocol_info')
        elif key == 'protocol' and len(info.get('sim_times') or []) != 1:
            problems.append(f'protocol: {ref} has {len(info.get("sim_times") or [])} experiments; a version\'s protocol has one')
    return problems


def misplaced_spec_keys(tests, verification):
    '''Keys in the wrong spec file, or in neither list.'''
    problems = []
    for k in tests:
        if k in IDENTITY_KEYS or k in TESTS_KEYS:
            continue
        where = 'verification_config.json' if k in VERIFICATION_KEYS else 'neither file (unknown key)'
        problems.append(f'tests.yaml has {k!r}, which belongs in {where}')
    for k in verification:
        if k in IDENTITY_KEYS or k in VERIFICATION_KEYS:
            continue
        where = 'tests.yaml' if k in TESTS_KEYS else 'neither file (unknown key)'
        problems.append(f'verification_config.json has {k!r}, which belongs in {where}')
    return problems


# ----------------------------------------------------------------------------------------------
# module_type / version / parameterisation
# ----------------------------------------------------------------------------------------------

def _has_source(path):
    '''Whether a directory under versions/ is a version: it has its modules config. A renamed or removed
    version can leave generated output behind (results/, plots/, reports, parameterisations' .omex
    archives), e.g. restored from CI's results cache.'''
    return any(e.endswith('_modules_config.json') for e in os.listdir(path))


@dataclass
class ModuleType:
    name: str
    dir: str

    @property
    def category(self):
        '''The category path above the outermost enclosing module_type ("" directly under modules/).'''
        return category_of(self.name)

    @property
    def group(self):
        '''Where the reports list it: the category, or the outermost module_type for one under modules/.'''
        return group_of(self.name)

    @property
    def parent(self):
        '''The module_type it is nested in, or None.'''
        return parent_of(self.name)

    @property
    def nested(self):
        '''The module_types nested directly in it.'''
        return nested_in(self.name)

    @property
    def library(self):
        '''The library (modules/ directory) it is in.'''
        return library_of(self.dir)

    @property
    def is_primary(self):
        '''In this repo's modules/ (not an extra library).'''
        return self.library == library_dirs()[0]

    @property
    def relpath(self):
        return os.path.relpath(self.dir, self.library).replace(os.sep, '/')

    @property
    def location(self):
        '''The directory it sits in, relative to modules/ (e.g. "cell/neuron/soma"; "" under modules/).'''
        return os.path.dirname(self.relpath)

    @property
    def versions_dir(self):
        return os.path.join(self.dir, VERSIONS)

    @property
    def html_path(self):
        return os.path.join(self.dir, f'{self.name}.html')

    def version_names(self):
        if not os.path.isdir(self.versions_dir):
            return []
        return sorted((d for d in os.listdir(self.versions_dir)
                       if os.path.isdir(os.path.join(self.versions_dir, d)) and not d.startswith('.')
                       and _has_source(os.path.join(self.versions_dir, d))), key=str.lower)

    def versions(self):
        return [load_version(self.name, v) for v in self.version_names()]

    def version(self, name):
        return load_version(self.name, name)

    @property
    def reviewed(self):
        vs = self.versions()
        return bool(vs) and all(v.reviewed for v in vs)


def source_figures_problems(entries, item_names, index_keys):
    '''Problems with a source_figures.json's ``entries``: each an object with the required keys of
    ``index_keys`` (directory_schema.json: parameterisation.subdirectories.source_figures.index_keys) and
    no keys beyond its optional ones; "items", when given, a list of the parameterisation's data item
    names (``item_names``, Parameterisation.item_names).'''
    if not isinstance(entries, list):
        return ['source_figures.json is not a list of figures']
    problems = []
    allowed = set(index_keys['required']) | set(index_keys.get('optional', []))
    for n, e in enumerate(entries):
        where = f'source_figures.json[{n}]' + (f' ({e.get("file")})' if isinstance(e, dict) and e.get('file') else '')
        if not isinstance(e, dict):
            problems.append(f'{where}: not an object')
            continue
        problems += [f'{where}: missing "{k}"' for k in index_keys['required'] if not e.get(k)]
        problems += [f'{where}: unknown key "{k}" (allowed: {", ".join(sorted(allowed))})' for k in sorted(set(e) - allowed)]
        if 'items' in e:
            items = e['items']
            if not isinstance(items, list) or not all(isinstance(i, str) for i in items):
                problems.append(f'{where}: "items" must be a list of data item names')
                continue
            unknown = [i for i in items if i not in item_names]
            if unknown:
                problems.append(f'{where}: "items" names {unknown}, not data items of the parameterisation '
                                f'(its items: {sorted(item_names) or "none"})')
    return problems


def figure_items(figures, items):
    '''
    The plotted data items each source figure pairs with, parallel to ``figures``: a figure takes the
    ``items`` (plot order, duplicates dropped) its "items" lists, each item going to the first figure
    listing it. A figure may overlay several experiments, so it can take several items. When no figure
    lists "items", exactly one figure takes every item; several figures without "items" take none (nothing
    says which item belongs to which), nor does any figure when an item is unknown (None: a result from
    before plots recorded their items).
    '''
    names = list(dict.fromkeys(items))
    if not any('items' in f for f in figures):
        return [names if len(figures) == 1 and None not in names else [] for _ in figures]
    taken, groups = set(), []
    for f in figures:
        groups.append([i for i in names if i in (f.get('items') or []) and i not in taken])
        taken |= set(groups[-1])
    return groups


@dataclass
class Parameterisation:
    '''A named parameter set of a version (same maths, its own values, data and set-ups):
    <version>/parameterisations/<name>/.'''
    version: 'Version'
    name: str

    @property
    def dir(self):
        return os.path.join(self.version.parameterisations_dir, self.name)

    @property
    def key(self):
        return f'{self.version.key}/{self.name}'

    @property
    def id(self):
        return safe_id(f'{self.version.id}__{self.name}')

    def path(self, suffix):
        return os.path.join(self.dir, f'{self.name}_{suffix}')

    @property
    def parameters_path(self):
        return self.path('parameters.json')

    @property
    def obs_data_path(self):
        return self.path('obs_data.json')

    @property
    def params_for_id_path(self):
        return self.path('params_for_id.json')

    @property
    def calibrated_parameters_path(self):
        return self.path('calibrated_parameters.json')

    @property
    def calibration_path(self):
        return self.path('calibration.json')

    @property
    def has_obs_data(self):
        return os.path.isfile(self.obs_data_path)

    @property
    def obs_data_name(self):
        if not self.has_obs_data:
            return None
        with open(self.obs_data_path) as f:
            return json.load(f).get('obs_data_name')

    @property
    def is_default(self):
        return self.name == self.version.default_parameterisation_name

    @property
    def validation(self):
        '''This parameterisation's validation spec: {baseline: {...}, calibrate: {...}}.'''
        return ((self.version.spec.get('validation') or {}).get(self.name)) or {}

    @property
    def source_figures_dir(self):
        return os.path.join(self.dir, SOURCE_FIGURES)

    def source_figures(self):
        '''Screenshots of the publication figures/tables the parameterisation's data were extracted from:
        source_figures/source_figures.json lists [{"file", "source", "caption", "items"}], file relative to
        source_figures/; the optional items names the data items the figure holds (item_names). Returned
        with file relative to the version directory.'''
        index = os.path.join(self.source_figures_dir, SOURCE_FIGURES_INDEX)
        if not os.path.isfile(index):
            return []
        with open(index) as f:
            entries = json.load(f)
        return [dict(e, file=os.path.relpath(os.path.join(self.source_figures_dir, e['file']), self.version.dir))
                for e in entries]

    def item_names(self):
        '''The names of the parameterisation's data items, which a source figure's "items" may list and
        the validation plots are named by: the data_item_name of every data_items and prediction_items
        entry of its obs_data files (*obs_data.json in its directory and the obs_data its validation
        names), and the compared model outputs (the keys of "variables") of a CSV baseline.'''
        files = {os.path.join(self.dir, f) for f in (os.listdir(self.dir) if os.path.isdir(self.dir) else [])
                 if f.endswith('obs_data.json')}
        files |= {os.path.join(self.version.dir, e['obs_data']) for e in self.validation.values()
                  if isinstance(e, dict) and e.get('obs_data')}
        names = set()
        for path in files:
            if os.path.isfile(path):
                with open(path, encoding='utf-8-sig') as f:
                    obs = json.load(f)
                names |= {i['data_item_name'] for i in (obs.get('data_items') or []) + (obs.get('prediction_items') or [])
                          if i.get('data_item_name')}
        baseline = self.validation.get('baseline') or {}
        if isinstance(baseline, dict) and baseline.get('data'):
            names |= set(baseline.get('variables') or {})
        return names

    def needs_source_figures(self):
        '''True when the parameterisation's validation data were extracted from a publication (a paper or a
        book): a validation entry with a source and source_kind "publication" (the default when a
        source is given; "dataset" and "synthetic" are exempt).'''
        return any(isinstance(e, dict) and e.get('source') and e.get('source_kind', 'publication') == 'publication'
                   for e in self.validation.values())

    def parameters(self):
        '''The parameterisation's own rows, then the version's globals, TODO values filled from review proposals.'''
        return self.version._apply_proposals(read_parameters(self.parameters_path, self.version.kinds))

    @property
    def results_dir(self):
        return os.path.join(self.version.results_dir, PARAMETERISATIONS, self.name)

    @property
    def calibrated_parameters_result_path(self):
        '''Where validation_test_calibrate writes the calibrated parameters: the results folder, not the
        library (``calibrate keep`` copies them to calibrated_parameters_path).'''
        return os.path.join(self.results_dir, os.path.basename(self.calibrated_parameters_path))

    @property
    def calibration_result_path(self):
        '''Where validation_test_calibrate writes its summary (``calibrate keep`` copies it to calibration_path).'''
        return os.path.join(self.results_dir, os.path.basename(self.calibration_path))

    def data_files(self):
        '''Every file of the parameterisation except its parameters.'''
        if not os.path.isdir(self.dir):
            return []
        return sorted(f for f in os.listdir(self.dir)
                      if f != os.path.basename(self.parameters_path) and not f.endswith('.omex')
                      and f != SOURCE_FIGURES)   # .omex: generated



@dataclass
class Version:
    '''One version of a module_type: its config entry, spec and parameterisations. It is what the tests
    run (the old Module + Component in one).'''
    mtype: ModuleType
    name: str
    config: dict               # the version's config entry, libcuflynx key names
    spec: dict
    raw_entry: dict = field(default_factory=dict)

    # --- names ------------------------------------------------------------------------------
    @property
    def dir(self):
        return os.path.join(self.mtype.versions_dir, self.name)

    @property
    def stem(self):
        return f'{self.mtype.name}_{self.name}'

    @property
    def key(self):
        '''<module_type>/<version>: the pytest id and --component value.'''
        return f'{self.mtype.name}/{self.name}'

    @property
    def id(self):
        return safe_id(f'{self.mtype.name}__{self.name}')

    @property
    def label(self):
        return f'{self.mtype.name} ({self.name})'

    @property
    def vessel_type(self):
        return self.mtype.name

    @property
    def BC_type(self):
        return self.name

    @property
    def module_type(self):
        '''The CellML component (libcuflynx's module_type; PhLynx's component_type).'''
        return self.config.get('module_type')

    @property
    def category(self):
        return self.mtype.category

    @property
    def format(self):
        return self.config.get('module_format', 'cellml')

    @property
    def is_supermodule(self):
        return self.format == 'supermodule'

    @property
    def reviewed(self):
        return bool(self.spec.get('reviewed', False))

    @property
    def licence(self):
        '''The config entry's SPDX licence id (None when missing).'''
        return self.config.get('licence')

    @property
    def creators(self):
        '''The config entry's creator names ([] until given in review).'''
        c = self.config.get('creator') or []
        return [c] if isinstance(c, str) else list(c)

    @property
    def required_citations(self):
        '''The bib keys of the papers the version's model is built on (config "required_citations").'''
        return list(self.config.get('required_citations') or [])

    @property
    def uncertain_citations(self):
        '''The required citations that are a best guess still to confirm ("required_citations_uncertain").'''
        return list(self.config.get('required_citations_uncertain') or [])

    def submodule_citations(self):
        '''A supermodule's submodules' required citations, recursively: [(Version, key, uncertain)], each
        (version, key) once, in submodule order.'''
        out, seen = [], set()

        def walk(version):
            for s in version.submodules:
                try:
                    sub = _load_version_cached(s['module_type'], s['module_subtype'])
                except (OSError, ValueError, KeyError):
                    continue
                unc = set(sub.uncertain_citations)
                for k in sub.required_citations:
                    if (sub.key, k) not in seen:
                        seen.add((sub.key, k))
                        out.append((sub, k, k in unc))
                walk(sub)
        walk(self)
        return out

    # --- files ------------------------------------------------------------------------------
    def path(self, suffix):
        return os.path.join(self.dir, f'{self.stem}_{suffix}')

    @property
    def cellml_path(self):
        return self.path('modules.cellml')

    @property
    def config_path(self):
        return self.path('modules_config.json')

    @property
    def units_path(self):
        return self.path('units.cellml')

    @property
    def spec_path(self):
        '''<module_type>_<version>_tests.yaml: review and record-keeping (TESTS_KEYS).'''
        return self.path('tests.yaml')

    @property
    def verification_config_path(self):
        '''<module_type>_<version>_verification_config.json: what the checks run (VERIFICATION_KEYS).'''
        return self.path('verification_config.json')

    @property
    def html_path(self):
        return os.path.join(self.dir, f'{self.stem}.html')

    @property
    def plots_dir(self):
        return os.path.join(self.dir, 'plots')

    @property
    def figures_dir(self):
        return os.path.join(self.dir, FIGURES)

    def _figure_entries(self):
        return [{'file': e} if isinstance(e, str) else e for e in self.spec.get('figures') or []]

    def figures(self):
        '''The module's figures for its report (tests.yaml "figures": [{"file", "caption"}], file relative to
        figures/, or a bare file name): [{"file" (relative to the version directory), "caption", "missing"}].'''
        out = []
        for e in self._figure_entries():
            path = os.path.normpath(os.path.join(self.figures_dir, e.get('file') or ''))
            out.append({'file': os.path.relpath(path, self.dir), 'caption': e.get('caption') or '',
                        'missing': not os.path.isfile(path)})
        return out

    def figure_problems(self):
        '''What is wrong with the "figures" entries: a file missing or not an image directly in figures/, or
        no caption. A figure with no caption tells a reader nothing; figures/ stays flat to keep this check
        and the page simple.'''
        problems = []
        for e in self._figure_entries():
            f = e.get('file') if isinstance(e, dict) else None
            if not f:
                problems.append(f'figures: an entry has no file: {e!r}')
                continue
            path = os.path.normpath(os.path.join(self.figures_dir, f))
            if os.path.dirname(path) != self.figures_dir or not re.match(FIGURE_PATTERN, os.path.basename(path)):
                problems.append(f'figures: {f} is not an image (svg, png, jpg) directly in figures/')
            elif not os.path.isfile(path):
                problems.append(f'figures: {f} is not in figures/')
            if not e.get('caption'):
                problems.append(f'figures: {f} has no caption')
        return problems

    @property
    def results_dir(self):
        return os.path.join(self.dir, 'results')

    @property
    def risk_dir(self):
        return os.path.join(self.dir, 'risk')

    @property
    def parameterisations_dir(self):
        '''<version>/parameterisations/.'''
        return os.path.join(self.dir, PARAMETERISATIONS)

    # --- parameterisations ------------------------------------------------------------------
    @property
    def default_parameterisation_name(self):
        return self.config.get(DEFAULT_KEY) or DEFAULT_PARAMETERISATION

    def parameterisation_names(self):
        root = self.parameterisations_dir
        if not os.path.isdir(root):
            return []
        names = sorted(d for d in os.listdir(root) if os.path.isdir(os.path.join(root, d)) and not d.startswith('.'))
        # the default parameterisation first
        return sorted(names, key=lambda n: (n != self.default_parameterisation_name, n.lower()))

    def parameterisations(self):
        return [Parameterisation(self, n) for n in self.parameterisation_names()]

    def parameterisation(self, name=None):
        return Parameterisation(self, name or self.default_parameterisation_name)

    @property
    def default_parameterisation(self):
        return self.parameterisation()

    # --- parameters -------------------------------------------------------------------------
    @property
    def kinds(self):
        if self.is_supermodule:
            # no variables_and_units: its parameterisation rows are {var}_{submodule} or the declared globals
            return {g: 'global_constant' for g in self.supermodule_globals}
        return {v[0]: v[3].strip() for v in self.config.get('variables_and_units') or []}

    @functools.cached_property
    def _parameters(self):
        return self.default_parameterisation.parameters()

    def parameters(self):
        '''The default parameterisation's parameters: the version's own constants / BCs, then globals.'''
        return self._parameters

    def _apply_proposals(self, params):
        # A TODO value with a proposed value in the spec's reference_proposals is used (marked
        # proposed) so a version prepared for review can be tested before the proposal is applied.
        for var, prop in (self.spec.get('reference_proposals') or {}).items():
            if not isinstance(prop, dict) or 'value' not in prop:
                continue
            for p in params:
                if p.variable_name == var and p.is_todo:
                    p.value, p.proposed = str(prop['value']), True
        return params

    def unsourced_parameters(self):
        return [p.variable_name for p in self.parameters() if not p.is_sourced]

    def todo_parameters(self):
        return [p.variable_name for p in self.parameters() if p.is_todo]

    def boundary_conditions(self):
        return [p for p in self.parameters() if p.kind == 'boundary_condition']

    def variables(self):
        return [v for v in self.config.get('variables_and_units') or [] if v[3].strip() == 'variable']

    def all_sourced(self):
        return all(p.is_sourced for p in self.parameters())

    # --- supermodules -----------------------------------------------------------------------
    @property
    def module_array_path(self):
        '''<module_type>_<version>_module_array.json: a supermodule version's instances and their coupling.'''
        return self.path('module_array.json')

    @functools.cached_property
    def submodules(self):
        '''A supermodule's instance records, read and checked by libcuflynx from its module array
        (``module_array_path``); [] for a component.'''
        if not self.is_supermodule:
            return []
        from libcuflynx.utilities.config_schemas import load_supermodule_array, normalise_supermodule_entry
        entry = normalise_supermodule_entry(self.raw_entry, self.config_path)
        return load_supermodule_array(entry, self.config_path)

    @property
    def instance_parameters_path(self):
        '''A supermodule version's template, the values a new instance of it starts from: its default
        parameterisation's parameters file (its instances' values nested under their names).'''
        return os.path.join(self.parameterisations_dir, self.default_parameterisation_name,
                            f'{self.default_parameterisation_name}_parameters.json')

    @functools.cached_property
    def instance_parameters(self):
        '''{instance: {path: parameter}} of a supermodule's template (``instance_parameters_path``): each
        instance of its module array (``{}`` when the template gives it nothing), its values by their path
        in it (``E_A``; ``i_M/rho_M`` in a nested supermodule instance); {} for a component.'''
        if not self.is_supermodule:
            return {}
        from libcuflynx.utilities import parameters_file as pf
        doc = (pf.read_parameters_file(self.instance_parameters_path, kind=pf.MODULE)
               if os.path.isfile(self.instance_parameters_path) else {})
        out = {}
        for sub in self.submodules:
            node = doc.get(sub['name']) or {}
            flat = {}

            def walk(n, prefix):
                for k, v in n.items():
                    if pf.is_leaf(v):
                        flat['/'.join(prefix + [k])] = v
                    else:
                        walk(v, prefix + [k])
            walk(node, [])
            out[sub['name']] = flat
        return out

    @property
    def submodule_names(self):
        return [s['name'] for s in self.submodules]

    @property
    def supermodule_globals(self):
        '''The global constants a supermodule's parameterisation may set (spec supermodule.globals).'''
        return list((self.spec.get('supermodule') or {}).get('globals') or SUPERMODULE_DEFAULT_GLOBALS)


def load_module_type(name):
    return ModuleType(name, module_type_dir(name))


@functools.lru_cache(maxsize=None)
def _load_version_cached(mt_name, version):
    return _load_version(mt_name, version)


def _load_version(mt_name, version):
    # a module_type in several libraries: the version is in one of them
    dirs = module_type_dirs(mt_name)
    vdir_of = [d for d in dirs if os.path.isdir(os.path.join(d, VERSIONS, version))]
    mtype = ModuleType(mt_name, vdir_of[0]) if vdir_of else load_module_type(mt_name)
    vdir = os.path.join(mtype.versions_dir, version)
    stem = f'{mt_name}_{version}'
    cfg_path = os.path.join(vdir, f'{stem}_modules_config.json')
    with open(cfg_path) as f:
        raw = json.load(f)
    if len(raw) != 1:
        raise ValueError(f'{cfg_path}: a version config has exactly one entry, not {len(raw)}')
    entry = entry_from_file(raw[0], cfg_path)
    tests, verification = read_spec_files(vdir, stem)
    spec = merge_spec(tests, verification)
    if isinstance(spec.get('review'), str):
        spec['review_file'] = spec['review']
        # relative to the root of the repo the version is in (an extra library's version: that library's)
        spec['review'] = read_review(spec['review'], os.path.dirname(mtype.library))
    return Version(mtype, version, entry, spec, raw[0])


def read_review(rel, repo_root=None):
    '''A shared review (tests.yaml's review: reviews/<name>_review.yaml, relative to the repo root).'''
    with open(os.path.join(repo_root or paths.roots().repo_root, rel)) as f:
        return yaml.safe_load(f) or {}


def load_version(mt_name, version):
    '''A version, loaded fresh (specs and parameters may have been edited).'''
    return _load_version(mt_name, version)


def all_versions(selectors=None, include_libraries=False):
    '''Every version of the primary library's (selected) module_types; include_libraries: of every
    library's, a module_type in several libraries contributing the versions of each.'''
    out = []
    for n in select_module_types(selectors, include_libraries):
        dirs = module_type_dirs(n) if include_libraries else [load_module_type(n).dir]
        out += [v for d in dirs for v in ModuleType(n, d).versions()]
    return out


def version_by_key(key):
    '''"<module_type>/<version>" (or the id "<module_type>__<version>") -> Version.'''
    if '/' in key:
        mt, v = key.split('/', 1)
        return load_version(mt, v)
    for n in module_type_names():
        for v in load_module_type(n).version_names():
            if safe_id(f'{n}__{v}') == key:
                return load_version(n, v)
    raise KeyError(key)


def version_index(include_libraries=False):
    '''(module_type, version) -> Version, for the whole (primary) library, or every library.'''
    out = {}
    for v in all_versions(include_libraries=include_libraries):
        out.setdefault((v.vessel_type, v.name), v)
    return out


# The alternative hearts became versions of heart (2026-10, nested module_types). A version name
# keeps the old module_subtype's port letters first: libcuflynx's vessel-port rule reads them.
HEART_VERSION_RENAMES = {
    ('heart_ASD', 'vp_wCont'): ('heart', 'vp_wCont_ASD'),
    ('heart_LVprop', 'vp'): ('heart', 'vp_LVprop'),
    ('heart_new_valve', 'vp'): ('heart', 'vp_new_valve'),
    ('heart_nonstiff', 'vp_wCont'): ('heart', 'vp_wCont_nonstiff'),
    ('heart_simple', 'vp'): ('heart', 'vp_simple'),
    ('heart_simple_2', 'vp'): ('heart', 'vp_simple_2'),
    ('heart_simple_OLD', 'vp'): ('heart', 'vp_simple_OLD'),
}


# circulatory_autogen built-ins whose maths the library's version under the restructure's name has since
# changed, kept as versions with the built-in's maths: the old pair maps to that version, so a model
# that names the built-in reproduces after renaming alone.
BUILTIN_SAME_MATHS = {
    ('SN_soma', 'nn'): ('soma', 'sympathetic_monolithic_OLD'),
    ('SN_varicosity', 'nn'): ('varicosity', 'sympathetic_monolithic_OLD'),
    ('SN_axon', 'nn'): ('axon', 'sympathetic_monolithic_OLD'),
}


# The 2026-10-06 restructure (tools/restructure_modules.py): types named by mechanism, versions by
# source, no nn prefixes; old pair -> new pair, written by the restructure.
RESTRUCTURE_RENAMES = os.path.join(paths.PACKAGE_CHECKOUT, 'tools', 'restructure_modules_renames.json')


@functools.lru_cache(maxsize=None)
def restructure_renames():
    '''(module_type, version) before the 2026-10-06 restructure -> (module_type, version) now.'''
    if not os.path.isfile(RESTRUCTURE_RENAMES):
        return {}
    with open(RESTRUCTURE_RENAMES) as f:
        return {tuple(r['from']): tuple(r['to']) for r in json.load(f)}


VERSION_RENAMES = 'version_renames.json'      # in a module library: renames made in its module PRs


def version_renames():
    '''(module_type, version) -> (module_type, version) renamed after the restructure, from each
    library's version_renames.json ([{"from": [mt, v], "to": [mt, v], "reason": ...}], in order, so a
    later entry may rename an earlier one's target again). A module PR that renames a version adds its
    entry here, so the rename and the map land together.'''
    out = {}
    for d in library_dirs():
        path = os.path.join(d, VERSION_RENAMES)
        if os.path.isfile(path):
            with open(path) as f:
                for r in json.load(f):
                    out[tuple(r['from'])] = tuple(r['to'])
    return out


def _chain(pair, renames):
    '''``pair`` followed through ``renames`` to its last name.'''
    seen = set()
    while pair in renames and pair not in seen:
        seen.add(pair)
        pair = renames[pair]
    return pair


@functools.lru_cache(maxsize=None)
def legacy_renames():
    '''(old module_type, old module_subtype) -> (module_type, version) for every pair that changed in
    the move to versions (ion channels, the sympathetic-neuron pieces, the supermodules), from
    tools/restructure_map.yaml, in the move of the alternative hearts into heart
    (HEART_VERSION_RENAMES), and in the 2026-10-06 restructure (restructure_renames(), applied after
    the others, so each old pair maps to today's pair). circulatory_autogen's own models still use
    the old pairs. The built-ins in BUILTIN_SAME_MATHS map to the version with their maths. Renames
    made in module PRs since (version_renames) are applied last.'''
    later = restructure_renames()
    path = os.path.join(paths.PACKAGE_CHECKOUT, 'tools', 'restructure_map.yaml')
    out = {}
    if os.path.isfile(path):
        with open(path) as f:
            m = yaml.safe_load(f)
        for mts in m['categories'].values():
            for mt, node in mts.items():
                for v, info in node['versions'].items():
                    r = re.match(r'^[\w/]+: \(([^,]+), ([^)]+)\)$', info['from'])
                    if r:
                        old = (r[1], r[2])
                    else:
                        r = re.match(r'supermodules/(\w+)', info['from'])
                        old = (r[1], 'supermodule')
                    new = HEART_VERSION_RENAMES.get((mt, v), (mt, v))
                    if old != new:
                        out[old] = new
    for old, new in HEART_VERSION_RENAMES.items():
        out.setdefault(old, new)
    out = {old: later.get(new, new) for old, new in out.items()}
    for old, new in later.items():
        out.setdefault(old, new)
    out.update(BUILTIN_SAME_MATHS)
    # renames from module PRs (version_renames), applied last and followed to the newest name
    newest = version_renames()
    out = {old: _chain(new, newest) for old, new in out.items()}
    for old in newest:
        out.setdefault(old, _chain(old, newest))
    return {old: new for old, new in out.items() if old != new}


# ----------------------------------------------------------------------------------------------
# compatibility: the tests and tools that took a module name
# ----------------------------------------------------------------------------------------------

def load_module(name):
    '''A ModuleType (the old per-module object); .versions() replaces .components().'''
    return load_module_type(name)
