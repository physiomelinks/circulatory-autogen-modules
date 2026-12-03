"""
Unit tests of the report's informational features: the licence / creator keys, the contents summary
bar, the libcellml unit-consistency check (mapped to equations), the supermodule structure view and
the version's figures. No model is generated or simulated.
"""
import dataclasses
import json
import os
import shutil
from types import SimpleNamespace

from physiome_modules_testing import checks, report
from physiome_modules_testing.library import (DEFAULT_LICENCE, ModuleType, load_version, normalise_config_entry, to_phlynx_entry,
                                 with_record_keys)


# ---- licence and creator ------------------------------------------------------------------------

def test_record_keys_inserted_after_default_parameterisation_and_carried_through():
    entry = {'module_type': 'm', 'module_subtype': 'v', 'component_file': 'f.cellml', 'component_type': 'c',
             'default_parameterisation': 'default', 'entrance_ports': []}
    out = with_record_keys(entry)
    assert list(out) == ['module_type', 'module_subtype', 'component_file', 'component_type', 'default_parameterisation',
                         'licence', 'creator', 'entrance_ports']
    assert out['licence'] == DEFAULT_LICENCE and out['creator'] == []
    # existing values are kept
    assert with_record_keys(dict(entry, licence='MIT', creator=['A. Author']))['creator'] == ['A. Author']
    # both config formats carry them
    assert normalise_config_entry(out)['licence'] == DEFAULT_LICENCE
    assert to_phlynx_entry(normalise_config_entry(out))['creator'] == []


def test_version_page_shows_licence_and_unset_creator():
    v = load_version('Lotka_Volterra', 'Lotka1925_v01')
    assert v.licence == 'CC0-1.0' and v.creators == []
    ctx = report.version_context(v)
    assert ctx['licence_url'] == 'https://spdx.org/licenses/CC0-1.0.html'
    html = report._env().get_template('version.html').render(**ctx)
    assert 'creator: not set (to be given in review)'.lower() in html.lower()
    assert 'https://spdx.org/licenses/CC0-1.0.html' in html


# ---- contents summary ---------------------------------------------------------------------------

def test_contents_of_a_small_version():
    v = load_version('Lotka_Volterra', 'Lotka1925_v01')
    c = report.contents(v)
    assert {k: c[k] for k in ('states', 'algebraic', 'parameters', 'boundary_conditions', 'ports', 'equations')} == \
        {'states': 2, 'algebraic': 0, 'parameters': 6, 'boundary_conditions': 0, 'ports': 0, 'equations': 2}
    assert c['parameterisations'] == len(v.parameterisation_names())
    bar = report.contents_bar(v, c, v.id)
    assert [b['key'] for b in bar] == ['states', 'algebraic', 'parameters', 'boundary_conditions', 'ports', 'equations',
                                       'parameterisations']
    assert all(b['about'] and b['href'].startswith('#') for b in bar)


def test_contents_of_a_supermodule_sum_its_parts():
    v = load_version('neuron', 'sympathetic')
    c = report.contents(v)
    assert c['parts'] == 3 and c['levels'] == 2
    parts = [report.contents(load_version(s['module_type'], s['module_subtype'])) for s in v.submodules]
    assert c['states'] == sum(p['states'] for p in parts) > 0
    assert [b['key'] for b in report.contents_bar(v, c, v.id)][:2] == ['parts', 'levels']


# ---- unit consistency ---------------------------------------------------------------------------

TINY_CELLML = '''<?xml version='1.0' encoding='UTF-8'?>
<model name="tiny" xmlns="http://www.cellml.org/cellml/1.1#" xmlns:cellml="http://www.cellml.org/cellml/1.1#">
    <component name="tiny">
        <variable name="t" public_interface="in" units="second"/>
        <variable name="k" public_interface="in" units="per_second"/>
        <variable name="V" public_interface="in" units="volt"/>
        <variable name="x" initial_value="1" public_interface="out" units="metre"/>
        <variable name="y" public_interface="out" units="metre"/>
        <variable name="z" public_interface="out" units="metre"/>
        <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><eq/><apply><diff/><bvar><ci>t</ci></bvar><ci>x</ci></apply>
                <apply><times/><ci>k</ci><ci>x</ci></apply></apply>
            <apply><eq/><ci>y</ci><apply><plus/><ci>x</ci><ci>V</ci></apply></apply>
            <apply><eq/><ci>z</ci><ci>x</ci></apply>
        </math>
    </component>
</model>
'''
TINY_UNITS = '''<?xml version='1.0' encoding='UTF-8'?>
<model name="Units" xmlns="http://www.cellml.org/cellml/1.1#" xmlns:cellml="http://www.cellml.org/cellml/1.1#">
    <units name="per_second"><unit exponent="-1" units="second"/></units>
</model>
'''


def _tiny_version(tmp_path, cellml=TINY_CELLML):
    (tmp_path / 'tiny.cellml').write_text(cellml)
    (tmp_path / 'tiny_units.cellml').write_text(TINY_UNITS)
    (tmp_path / 'tiny_config.json').write_text('[]')
    return SimpleNamespace(cellml_path=str(tmp_path / 'tiny.cellml'), units_path=str(tmp_path / 'tiny_units.cellml'),
                           config_path=str(tmp_path / 'tiny_config.json'), results_dir=str(tmp_path / 'results'),
                           is_supermodule=False, format='cellml', module_type='tiny')


def test_unit_consistency_maps_the_failing_equation(tmp_path):
    v = _tiny_version(tmp_path)
    r = checks.unit_consistency(v)
    assert r['status'] == checks.UNITS_INCONSISTENT
    assert r['n_failures'] == 1 and r['n_equations'] == 1
    (f,) = r['failures']
    assert f['variable'] == 'y' and f['equation_index'] == 1      # y = x + V: metre + volt
    assert f['kind'] == 'not equivalent'
    assert {s['units'] for s in f['sides']} == {'metre', 'volt'}
    with open(os.path.join(v.results_dir, 'unit_consistency.json')) as fh:
        assert json.load(fh)['n_failures'] == 1
    # the page block lists only the failing equation, rendered as the page renders equations
    ctx = report.unit_consistency_context(v, ['eq0', 'eq1', 'eq2'])
    assert [g['latex'] for g in ctx['equations']] == ['eq1']


def test_unit_consistency_nothing_shown_when_consistent(tmp_path):
    consistent = TINY_CELLML.replace('<apply><plus/><ci>x</ci><ci>V</ci></apply>', '<ci>x</ci>')
    v = _tiny_version(tmp_path, consistent)
    assert checks.unit_consistency(v)['status'] == checks.UNITS_CONSISTENT
    assert report.unit_consistency_context(v, []) is None


VARIABLE_EXPONENT = '<apply><divide/><apply><power/><ci>x</ci><ci>n</ci></apply><apply><power/><ci>x</ci><apply><minus/><ci>n</ci><cn cellml:units="dimensionless">1</cn></apply></apply></apply>'


def _with_variable_exponent(cellml):
    '''z = x^n / x^(n-1): metre for every n, but libcellml can only check it for a given value of n.'''
    return (cellml.replace('<variable name="V" public_interface="in" units="volt"/>',
                           '<variable name="V" public_interface="in" units="volt"/>\n        '
                           '<variable name="n" public_interface="in" units="dimensionless"/>')
                  .replace('<apply><eq/><ci>z</ci><ci>x</ci></apply>', f'<apply><eq/><ci>z</ci>{VARIABLE_EXPONENT}</apply>'))


def test_unit_consistency_variable_exponent_is_not_checked_rather_than_inconsistent(tmp_path):
    consistent = TINY_CELLML.replace('<apply><plus/><ci>x</ci><ci>V</ci></apply>', '<ci>x</ci>')
    v = _tiny_version(tmp_path, _with_variable_exponent(consistent))
    r = checks.unit_consistency(v)
    assert r['status'] == checks.UNITS_NOT_CHECKED
    assert r['n_failures'] == 0 and r['n_equations'] == 0
    assert r['message'] == '1 equation libcellml can check only for particular values of a variable exponent'
    (f,) = r['failures']
    assert f['kind'] == 'conditional' and f['variable'] == 'z' and f['equation_index'] == 2
    # the page still lists the equation, so it can be checked by hand
    ctx = report.unit_consistency_context(v, ['eq0', 'eq1', 'eq2'])
    assert [g['latex'] for g in ctx['equations']] == ['eq2']


def test_unit_consistency_variable_exponent_beside_a_real_failure(tmp_path):
    v = _tiny_version(tmp_path, _with_variable_exponent(TINY_CELLML))
    r = checks.unit_consistency(v)
    assert r['status'] == checks.UNITS_INCONSISTENT
    assert r['n_failures'] == 1 and r['n_equations'] == 1
    assert r['message'] == ('1 equation with inconsistent units; '
                            '1 equation libcellml can check only for particular values of a variable exponent')
    assert sorted(f['kind'] for f in r['failures']) == ['conditional', 'not equivalent']


def test_unit_consistency_not_applicable_to_a_supermodule():
    assert checks.unit_consistency(load_version('neuron', 'sympathetic'), save=False)['status'] == checks.NOT_APPLICABLE


# ---- supermodule structure ----------------------------------------------------------------------

def test_supermodule_structure_of_the_sympathetic_neuron():
    v = load_version('neuron', 'sympathetic')
    sv = report.supermodule_structure(v)
    parts = {p['name']: p for p in sv['parts']}
    assert list(parts) == ['soma', 'axon', 'varicosity']
    assert parts['soma']['is_supermodule'] and parts['varicosity']['is_supermodule']
    assert parts['axon']['href'].endswith('axon_sympathetic_monolithic_v01.html')
    # soma's membrane drives the axon, the axon drives the varicosity's membrane (resolved per_submodule_*)
    edges = {(e['src'], e['src_inner'], e['dst'], e['dst_inner']): e for e in sv['edges']}
    assert set(edges) == {('soma', 'membrane', 'axon', None), ('axon', None, 'varicosity', 'membrane')}
    assert edges[('soma', 'membrane', 'axon', None)]['ports'] == ['VI_port']
    # its template gives the axon its version's default values, so it sets nothing of its own; R, F, T
    # are globals
    assert parts['axon']['overrides'] == []
    assert {'R', 'F', 'T'} <= set(sv['globals'])
    assert 'click p_soma' in sv['mermaid'] and 'p_soma -->' in sv['mermaid']
    assert [n['name'] for n in sv['tree']] == ['soma', 'axon', 'varicosity']
    assert sv['tree'][0]['children']


def test_supermodule_structure_of_the_heart_shows_what_it_sets_for_each_chamber():
    sv = report.supermodule_structure(load_version('heart', 'Argus2026_v01'))
    parts = {p['name']: p for p in sv['parts']}
    # the template's values that differ from the chamber's default
    assert {o['name'] for o in parts['lv']['overrides']} == {'lv/E_A', 'lv/E_B', 'lv/q_init'}
    assert {o['var'] for o in parts['ra']['overrides']} >= {'E_A', 'E_B', 'q_us', 'q_init'}
    assert parts['clock']['overrides'] == []


def test_nested_supermodule_shows_its_outside_coupling():
    sv = report.supermodule_structure(load_version('soma', 'sympathetic'))
    assert any(x['part'] == 'membrane' and x['external'] == 'axon' and x['direction'] == 'out'
               and x['where'][0]['name'] == 'neuron/sympathetic' for x in sv['external'])
    assert report.supermodule_structure(load_version('Lotka_Volterra', 'Lotka1925_v01')) is None


# ---- figures ------------------------------------------------------------------------------------

def _version_with_figures(tmp_path, figures):
    '''Lotka-Volterra copied under tmp_path, with tests.yaml "figures" set to figures.'''
    v = load_version('Lotka_Volterra', 'Lotka1925_v01')
    mt = ModuleType(v.mtype.name, str(tmp_path))
    shutil.copytree(v.dir, os.path.join(mt.versions_dir, v.name))
    return dataclasses.replace(v, mtype=mt, spec=dict(v.spec, figures=figures))


def test_version_page_shows_its_figures(tmp_path):
    w = _version_with_figures(tmp_path, [{'file': 'cycle.svg', 'caption': 'The predator-prey **cycle**'}])
    os.makedirs(w.figures_dir)
    with open(os.path.join(w.figures_dir, 'cycle.svg'), 'w') as f:
        f.write('<svg xmlns="http://www.w3.org/2000/svg"/>')
    assert w.figures() == [{'file': 'figures/cycle.svg', 'caption': 'The predator-prey **cycle**', 'missing': False}]
    assert w.figure_problems() == []
    html = report._env().get_template('version.html').render(**report.version_context(w))
    assert '<img src="figures/cycle.svg"' in html and 'The predator-prey <strong>cycle</strong>' in html


def test_figure_problems_and_a_missing_figure(tmp_path):
    w = _version_with_figures(tmp_path, ['gone.png', {'file': '../escape.svg', 'caption': 'outside'},
                                         {'file': 'notes.txt', 'caption': 'not an image'}])
    assert w.figure_problems() == ['figures: gone.png is not in figures/', 'figures: gone.png has no caption',
                                   'figures: ../escape.svg is not an image (svg, png, jpg) directly in figures/',
                                   'figures: notes.txt is not an image (svg, png, jpg) directly in figures/']
    html = report._env().get_template('version.html').render(**report.version_context(w))
    assert 'Missing figure <code>figures/gone.png</code>' in html


def test_a_version_without_figures_has_no_figures_section():
    v = load_version('Lotka_Volterra', 'Lotka1925_v01')
    assert v.figures() == []
    html = report._env().get_template('version.html').render(**report.version_context(v))
    assert 'aria-label="Figures"' not in html


def test_assembled_site_holds_the_images_its_version_page_links_to(tmp_path):
    '''GitHub Pages serves site/ alone: a version's figures/ and its parameterisations' source_figures/
    images are copied beside its page, at the paths the page's <img src> give (and nothing else from them).'''
    import re
    import external_repo
    from physiome_modules_testing import paths
    root = external_repo.make(str(tmp_path / 'repo'))
    vdir = os.path.join(root, 'modules', 'boundary_conditions', external_repo.MT, 'versions', external_repo.VERSION)
    svg = '<svg xmlns="http://www.w3.org/2000/svg"/>'
    os.makedirs(os.path.join(vdir, 'figures'))
    with open(os.path.join(vdir, 'figures', 'bond_graph.svg'), 'w') as f:
        f.write(svg)
    with open(os.path.join(vdir, f'{external_repo.MT}_{external_repo.VERSION}_tests.yaml'), 'a') as f:
        f.write('figures:\n  - file: bond_graph.svg\n    caption: The bond graph\n')
    sf_dir = os.path.join(vdir, 'parameterisations', 'default', 'source_figures')
    os.makedirs(sf_dir)
    with open(os.path.join(sf_dir, 'fig2.png'), 'wb') as f:
        f.write(b'\x89PNG\r\n\x1a\n')
    with open(os.path.join(sf_dir, 'source_figures.json'), 'w') as f:
        json.dump([{'file': 'fig2.png', 'source': 'Author2000 Fig. 2', 'caption': 'outlet pressure'}], f)
    try:
        paths.configure(repo_root=root, library_dirs=[external_repo.library_modules_dir()], export=False)
        report.main(['--module', external_repo.MT, '--site'])
        site = paths.roots().site_dir
    finally:
        paths.reset()
        report._index_cache.clear()     # main() filled them from the repo under tmp_path
        report._contents_cache.clear()
    page = os.path.join(site, 'modules', 'boundary_conditions', external_repo.MT, 'versions', external_repo.VERSION,
                        f'{external_repo.MT}_{external_repo.VERSION}.html')
    with open(page) as f:
        srcs = re.findall(r'<img src="([^"]+)"', f.read())
    assert 'figures/bond_graph.svg' in srcs and 'parameterisations/default/source_figures/fig2.png' in srcs
    missing = [s for s in srcs if not os.path.isfile(os.path.join(os.path.dirname(page), s))]
    assert missing == []
    assert not os.path.exists(os.path.join(os.path.dirname(page), 'parameterisations', 'default', 'source_figures',
                                           'source_figures.json'))

# ---- structure warnings -------------------------------------------------------------------------

def test_version_page_lists_unused_variables_among_the_structure_warnings():
    import dataclasses
    from physiome_modules_testing.suite import test_structure as ts
    v = load_version('Lotka_Volterra', 'Lotka1925_v01')
    rows = v.config['variables_and_units'] + [['spare_k', 'dimensionless', 'access', 'constant']]
    extra = dataclasses.replace(v, config={**v.config, 'variables_and_units': rows})
    errors, warnings = ts.version_problems(extra)
    ctx = dict(report.version_context(v), structure={'errors': errors, 'warnings': warnings, 'known_issues': []})
    html = report._env().get_template('version.html').render(**ctx)
    assert 'Structural checks' in html and f'{ts.UNUSED_MESSAGE}: spare_k (config)' in html
