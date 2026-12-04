"""
The checks of a version whose bond graph is a CellDL document, <stem>_bondgraph.svg in its directory. A
version without one is not a bond graph, and both checks are N/A.

bondgraph_celldl_test     The document opens in the CellDL editor: an SVG whose celldl-rdf-metadata is Turtle
                          with one bgf:BondgraphModel; every bond element drawn as a celldl-Component and every
                          connection as a celldl-Connection between two of them; nothing drawn that the RDF
                          doesn't have. <stem>_bondgraph.ttl, when there is one, is the same graph. With the
                          CellDL bridge installed (below), the converter also makes CellML from it.
bondgraph_cellml_test     The document and the version's CellML are the same model: the CellML the converter
                          makes from the document simulates as the version's <stem>_modules.cellml does. A
                          version's source is its CellML or its CellDL document; with both, this test keeps them
                          the same, and where they differ the CellML is the one used and this test fails.
bondgraph_reactions_test  Every reaction annotated with a Rhea reaction (bqbiol:isVersionOf rhea:N, or
                          bqbiol:hasPart rhea:N for each reaction a lumped one combines) has Rhea's participants
                          and stoichiometry. Its participants are the species elements bonded to it (bqbiol:is
                          CHEBI:N on each), on the side the bond gives, the bond count their coefficient. The
                          direction may be reversed and one factor may scale every coefficient; a difference
                          only in H+ or H2O is a warning; any other fails. Rhea's reactions are read from the
                          package's cache (physiome_modules_testing/rhea.py).

CellML is made from a document by PhLynx's converter, @physiomelinks/bg2cellml (the celldl2cellml repo), with
the CellDL editor's BG-RDF framework, through physiome_modules_testing/bridges/celldl/convert.mjs under node (npm ci in
physiome_modules_testing/bridges/celldl, or set CELLDL_BRIDGE_DIR to a directory with its packages). Set BGRDF_DIR to a BG-RDF
checkout to convert with its ontology and templates instead of the bundled ones (e.g. for templates not released
yet). Without node or the bridge's packages, the conversion and bondgraph_cellml_test are not run.

The annotation format is BG-RDF's: see the CellDL editor's Annotations panel (FinbarArgus/CellDLEditorComponent,
src/plugins/bondgraph/annotations.ts) and bg2cellml's OMEX export of it.
"""
import contextlib
import io
import itertools
import json
import os
import re
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from fractions import Fraction

from physiome_modules_testing import checks, paths, rhea

BONDGRAPH_TESTS = ['bondgraph_celldl_test', 'bondgraph_reactions_test', 'bondgraph_cellml_test']
NOT_A_BONDGRAPH = 'not a bond graph: the version has no CellDL document (<version>_bondgraph.svg)'
NO_REACTIONS = 'the bond graph has no reactions'

BGF = 'https://bg-rdf.org/ontologies/bondgraph-framework#'
CELLDL = 'http://celldl.org/ontologies/celldl#'
BQBIOL = 'http://biomodels.net/biology-qualifiers/'
RDF_TYPE = 'http://www.w3.org/1999/02/22-rdf-syntax-ns#type'
IDENTIFIERS = 'https://identifiers.org/'
JUNCTIONS = {BGF + 'ZeroNode', BGF + 'OneNode'}
SOFT = {rhea.H_PLUS, rhea.WATER}


def document_path(version):
    return version.path('bondgraph.svg')


def is_bondgraph(version):
    return os.path.isfile(document_path(version))


# ---- reading a CellDL document -----------------------------------------------------------------

def _local(iri):
    return re.split(r'[#/]', str(iri))[-1]


def _tag(element):
    return element.tag.rsplit('}', 1)[-1]


def read_document(path):
    '''(svg root, rdflib graph, the model's URI, problems): the document's SVG and its BG-RDF.'''
    import rdflib
    problems = []
    root = ET.parse(path).getroot()
    if _tag(root) != 'svg':
        return root, None, None, [f'the document is not SVG (its root is <{_tag(root)}>)']
    metadata = next((e for e in root.iter() if e.get('id') == 'celldl-rdf-metadata'), None)
    if metadata is None:
        return root, None, None, ['no celldl-rdf-metadata: the SVG is not a CellDL document']
    if metadata.get('data-content-type', 'text/turtle') != 'text/turtle':
        problems.append(f'celldl-rdf-metadata is {metadata.get("data-content-type")}, not text/turtle')
    graph = rdflib.Graph()
    try:
        graph.parse(data=''.join(metadata.itertext()), format='turtle', publicID=_base(path))
    except Exception as e:
        return root, None, None, problems + [f'its Turtle does not parse: {e}']
    models = list(graph.subjects(rdflib.RDF.type, rdflib.URIRef(BGF + 'BondgraphModel')))
    if len(models) != 1:
        return root, graph, None, problems + [f'{len(models)} bgf:BondgraphModel in the document, not one']
    return root, graph, models[0], problems


def _base(path):
    return 'file://' + os.path.abspath(path)


def _ids(root, cls):
    return {e.get('id') for e in root.iter() if cls in (e.get('class') or '').split() and e.get('id')}


def celldl_problems(path, ttl_path=None):
    '''What would keep the CellDL editor from opening the document as a bond graph ([] when nothing).'''
    import rdflib
    from rdflib.compare import isomorphic
    root, graph, model, problems = read_document(path)
    if graph is None or model is None:
        return problems
    uri = rdflib.URIRef
    elements = set(graph.objects(model, uri(BGF + 'hasBondElement')))
    junctions = set(graph.objects(model, uri(BGF + 'hasJunctionStructure')))
    components, connections = _ids(root, 'celldl-Component'), _ids(root, 'celldl-Connection')
    for e in sorted(elements):
        if not any(str(t).startswith(BGF) for t in graph.objects(e, rdflib.RDF.type)):
            problems.append(f'{_local(e)} has no BG-RDF type')
        if _local(e) not in components:
            problems.append(f'{_local(e)} is not drawn (no celldl-Component with its id)')
    drawn = elements | junctions
    rdf_connections = set(graph.subjects(rdflib.RDF.type, uri(CELLDL + 'Connection')))
    for c in sorted(rdf_connections):
        if _local(c) not in connections:
            problems.append(f'connection {_local(c)} is not drawn')
        for end in ('hasSource', 'hasTarget'):
            node = graph.value(c, uri(BGF + end)) or graph.value(c, uri(CELLDL + end))
            if node is None:
                problems.append(f'connection {_local(c)} has no {end}')
            elif node not in drawn:
                problems.append(f'connection {_local(c)}: its {end[3:].lower()} {_local(node)} is not a bond element')
    known = {_local(e) for e in drawn} | {_local(c) for c in rdf_connections}
    for drawn_id in sorted((components | connections) - known):
        problems.append(f'{drawn_id} is drawn but not in the RDF')
    if ttl_path and os.path.isfile(ttl_path):
        ttl = rdflib.Graph()
        ttl.parse(ttl_path, format='turtle', publicID=_base(path))
        if not isomorphic(graph, ttl):
            problems.append(f'{os.path.basename(ttl_path)} is not the document\'s RDF')
    return problems


CELLDL_BRIDGE = os.path.join(paths.PACKAGE_DIR, 'bridges', 'celldl', 'convert.mjs')


class ConverterUnavailable(Exception):
    '''node or the CellDL bridge's packages aren't here: the conversion isn't run.'''


def convert(path, out_path):
    '''Makes CellML from the CellDL document ``path`` into ``out_path`` with PhLynx's converter; returns the bridge's
    report ({ok, issues, generator}). Raises ConverterUnavailable when it can't run.'''
    node = shutil.which('node')
    if not node:
        raise ConverterUnavailable('node is not installed')
    result = subprocess.run([node, CELLDL_BRIDGE, path, out_path], capture_output=True, text=True, timeout=600)
    if result.returncode == 3:
        raise ConverterUnavailable(result.stderr.strip()[:500])
    try:
        return json.loads(result.stdout.strip().splitlines()[-1])
    except (ValueError, IndexError):
        return {'ok': False, 'issues': [(result.stderr or result.stdout).strip()[-1500:] or 'the bridge failed'],
                'generator': None}


# ---- reactions and their participants ------------------------------------------------------------

@dataclass
class Participant:
    element: str
    species: str
    location: str
    chebi: str | None
    coefficient: Fraction        # negative on the left (a substrate), positive on the right (a product)


@dataclass
class Reaction:
    element: str
    rhea: str | None = None
    parts: list = field(default_factory=list)
    participants: list = field(default_factory=list)

    @property
    def annotated(self):
        return bool(self.rhea or self.parts)


def _identifier(iri, prefix):
    s = str(iri)
    for start in (f'{IDENTIFIERS}{prefix}:', f'http://identifiers.org/{prefix}:', f'{IDENTIFIERS}{prefix.lower()}:'):
        if s.startswith(start):
            return s[len(start):]
    return None


def reactions(graph, model):
    '''The model's reactions (elements whose class is a ...ReactionNode, or annotated with a Rhea reaction),
    each with its Rhea terms and participants: the chemical species elements bonded to it (a capacitor's
    potential, an electrical element, isn't one).'''
    import rdflib
    uri = rdflib.URIRef
    elements = set(graph.objects(model, uri(BGF + 'hasBondElement')))
    types = {e: {str(t) for t in graph.objects(e, rdflib.RDF.type)} for e in elements}
    rhea_of = {e: [i for i in (_identifier(o, 'rhea') for o in graph.objects(e, uri(BQBIOL + 'isVersionOf'))) if i]
               for e in elements}
    parts_of = {e: [i for i in (_identifier(o, 'rhea') for o in graph.objects(e, uri(BQBIOL + 'hasPart'))) if i]
                for e in elements}
    is_reaction = {e for e in elements
                   if any(t.endswith('ReactionNode') for t in types[e]) or rhea_of[e] or parts_of[e]}
    species = {e for e in elements - is_reaction if graph.value(e, uri(BGF + 'hasSpecies')) is not None
               and any('Chemical' in _local(t) for t in types[e])}
    junctions = set(graph.objects(model, uri(BGF + 'hasJunctionStructure'))) | {e for e in elements if types[e] & JUNCTIONS}
    bonds = []
    for c in graph.subjects(uri(BGF + 'hasSource'), None):
        source, target = graph.value(c, uri(BGF + 'hasSource')), graph.value(c, uri(BGF + 'hasTarget'))
        count = graph.value(c, uri(BGF + 'bondCount'))
        if source is not None and target is not None:
            bonds.append((source, target, Fraction(str(count)) if count is not None else Fraction(1)))
    out = []
    for r in sorted(is_reaction, key=str):
        reaction = Reaction(_local(r), (rhea_of[r] or [None])[0], parts_of[r])
        # walk out from the reaction through junctions; a bond into the reaction makes the far side its left
        stack = [(r, None, Fraction(1), frozenset([r]))]
        while stack:
            node, sign, scale, seen = stack.pop()
            for source, target, count in bonds:
                if node not in (source, target):
                    continue
                other = target if source == node else source
                if other in seen:
                    continue
                into = target == node
                side = sign if sign is not None else (-1 if into else 1)
                if other in species:
                    chebis = [_identifier(o, 'CHEBI') for o in graph.objects(other, uri(BQBIOL + 'is'))]
                    reaction.participants.append(Participant(
                        _local(other), str(graph.value(other, uri(BGF + 'hasSpecies'))),
                        str(graph.value(other, uri(BGF + 'hasLocation')) or ''),
                        next((f'CHEBI:{c}' for c in chebis if c), None), side * scale * count))
                elif other in junctions:
                    stack.append((other, side, scale * count, seen | {other}))
        out.append(reaction)
    return out


def annotated_chebis(version):
    '''Every ChEBI term on the version's bond graph's species.'''
    if not is_bondgraph(version):
        return []
    _, graph, model, _ = read_document(document_path(version))
    if model is None:
        return []
    return sorted({p.chebi for r in reactions(graph, model) for p in r.participants if p.chebi})


def annotated_rhea_ids(version):
    '''Every Rhea reaction the version's bond graph annotates.'''
    if not is_bondgraph(version):
        return []
    _, graph, model, _ = read_document(document_path(version))
    if model is None:
        return []
    return sorted({i for r in reactions(graph, model) for i in ([r.rhea] if r.rhea else []) + r.parts})


# ---- comparing a reaction with Rhea --------------------------------------------------------------

def _coefficient(text):
    '''A Rhea coefficient as (multiple of n, constant): "2" (0, 2), "n" (1, 0), "n+1" (1, 1).'''
    t = str(text).replace(' ', '')
    m = re.fullmatch(r'(\d*)n([+-]\d+)?', t)
    if m:
        return Fraction(int(m.group(1) or 1)), Fraction(int(m.group(2) or 0))
    return Fraction(0), Fraction(t)


def rhea_vector(entry):
    '''{(ChEBI, in|out|None): signed net coefficient} of a Rhea reaction: left negative. A polymer, its
    repeating unit's ChEBI term on both sides with indices n and n+1, nets to the units it gains; unlocated
    participants stay unlocated (compare places them where the model has them).'''
    nets = {}
    for p in entry['participants']:
        n, c = _coefficient(p.get('polymer_index') or '1')
        times = Fraction(str(p['coefficient']))
        n, c = n * times, c * times
        location = p['location']
        sign = -1 if p['side'] == 'L' else 1
        key = (p['chebi'], location)
        a, b = nets.get(key, (Fraction(0), Fraction(0)))
        nets[key] = (a + sign * n, b + sign * c)
    return {k: b for k, (a, b) in nets.items() if b != 0 or a != 0}


@dataclass
class Comparison:
    status: str                  # match, warn, fail
    text: str
    warnings: list = field(default_factory=list)


def _assignments(model_locations, rhea_locations):
    '''Ways to read Rhea's locations (in, out) as the model's; {None: None} for a reaction with none.'''
    rhea_locations = sorted({l for l in rhea_locations if l})
    if not rhea_locations:
        yield {None: None}
        return
    for chosen in itertools.permutations(sorted(model_locations), len(rhea_locations)):
        yield dict(zip(rhea_locations, chosen))


def compare(reaction, entries):
    '''Compare a reaction with its Rhea reaction (one entry) or the reactions it lumps (several).'''
    names = {p['chebi']: p['name'] for e in entries for p in e['participants'] if p['chebi']}
    names.update({p.chebi: p.species for p in reaction.participants if p.chebi and p.chebi not in names})
    missing = [p.element for p in reaction.participants if not p.chebi]
    if missing:
        return Comparison('fail', f'no ChEBI term on {", ".join(sorted(set(missing)))}')
    model = {}
    for p in reaction.participants:
        model[(p.chebi, p.location)] = model.get((p.chebi, p.location), 0) + p.coefficient
    model = {k: v for k, v in model.items() if v != 0}
    # a Rhea term the model writes more or less specifically (ChEBI is_a either way) stands for the model's
    model_chebis = {c for c, _ in model}
    notes, renamed = [], {}
    for chebi in sorted({p['chebi'] for e in entries for p in e['participants'] if p['chebi']} - model_chebis):
        matches = [c for c in model_chebis if rhea.related(c, chebi)]
        if len(matches) == 1:
            renamed[chebi] = matches[0]
            notes.append(f'{names.get(matches[0], matches[0])} ({matches[0]}) for Rhea\'s '
                         f'{names.get(chebi, chebi)} ({chebi}), by ChEBI is_a')
    vectors = []
    for e in entries:
        v = {}
        for (chebi, l), c in rhea_vector(e).items():
            key = (renamed.get(chebi, chebi), l)
            v[key] = v.get(key, 0) + c
        vectors.append(v)
    model_locations = {l for _, l in model}
    rhea_locations = {l for v in vectors for _, l in v}
    best = None
    for assignment in _assignments(model_locations, rhea_locations):
        if None in assignment and len(model_locations) > 1:
            continue                                  # Rhea's reaction isn't a transport but this one spans locations
        placed = []
        for v in vectors:
            ref = {}
            for (chebi, l), c in v.items():
                if l is not None:
                    where = assignment[l]
                else:
                    # a transport reaction's unlocated participant: wherever the model has that species
                    own = sorted({ml for mc, ml in model if mc == chebi})
                    where = own[0] if len(own) == 1 else assignment.get('in', next(iter(model_locations), None))
                key = (chebi, where)
                ref[key] = ref.get(key, 0) + c
            placed.append(ref)
        ref = placed[0] if len(placed) == 1 else _lumped(model, placed)
        result = _match(model, ref, names)
        if best is None or result[0] < best[0]:
            best = result
    if best is None:
        spans = 'spans ' + ' and '.join(sorted(model_locations)) if len(model_locations) > 1 else 'is in one location'
        kind = 'a transport' if any(l for v in vectors for _, l in v) else 'not a transport'
        return Comparison('fail', f'Rhea\'s reaction is {kind}, but this one {spans}')
    _, comparison = best
    if notes:
        comparison.text += ' (' + '; '.join(notes) + ')'
    return comparison


def _lumped(model, parts):
    '''The net reaction of ``parts`` that comes nearest the model's: each part times the multiplier (any sign,
    so either direction) a least-squares fit over the participants other than H+ and H2O gives, rounded to a
    simple fraction.'''
    import numpy as np
    keys = sorted({k for p in parts for k in p} | set(model), key=str)
    hard = [k for k in keys if k[0] not in SOFT]
    a = np.array([[float(p.get(k, 0)) for p in parts] for k in hard])
    b = np.array([float(model.get(k, 0)) for k in hard])
    multipliers = [Fraction(x).limit_denominator(12) for x in np.linalg.lstsq(a, b, rcond=None)[0]]
    net = {}
    for m, p in zip(multipliers, parts):
        for k, c in p.items():
            net[k] = net.get(k, 0) + m * c
    return {k: c for k, c in net.items() if c != 0}


def _match(model, ref, names):
    '''(cost, Comparison): the model's coefficients against k times Rhea's, for the best k.'''
    # H+ and H2O are compared loosely, unless they are all a reaction has (a proton leak)
    soft = SOFT if any(k[0] not in SOFT for k in set(model) | set(ref)) else set()
    hard = lambda d: {k: v for k, v in d.items() if k[0] not in soft}
    m, r = hard(model), hard(ref)
    shared = [k for k in m if k in r]
    if not shared:
        return 10 ** 6, Comparison('fail', 'no participant in common with Rhea\'s reaction')
    # the factor most participants agree on (1 or -1 first on a tie), so the report names the odd ones out
    ratios = [m[key] / r[key] for key in shared]
    k = max(ratios, key=lambda q: (ratios.count(q), abs(q) == 1, q > 0))
    label = lambda key: f'{names.get(key[0], key[0])} ({key[0]}{", " + key[1] if key[1] else ""})'
    problems = []
    for key in sorted(set(m) | set(r), key=str):
        want, have = k * r.get(key, 0), m.get(key, 0)
        if want == have:
            continue
        if key not in m:
            problems.append(f'missing {label(key)}: Rhea has {abs(want)}')
        elif key not in r:
            problems.append(f'extra {label(key)}')
        else:
            problems.append(f'{label(key)}: {abs(have)} where Rhea has {abs(want)}')
    warnings = []
    for key in sorted(set(model) | set(ref), key=str):
        if key[0] in soft and k * ref.get(key, 0) != model.get(key, 0):
            name = ('H+' if key[0] == rhea.H_PLUS else 'H2O') + (f' ({key[1]})' if key[1] else '')
            warnings.append(f'{name}: {abs(model.get(key, 0))} where Rhea has {abs(k * ref.get(key, 0))}')
    how = ('reversed' if k < 0 else 'as written') + (f', scaled by {abs(k)}' if abs(k) != 1 else '')
    if problems:
        return len(problems), Comparison('fail', '; '.join(problems), warnings)
    if warnings:
        return 0.5, Comparison('warn', f'matches ({how}) but for {"; ".join(warnings)}', warnings)
    return 0, Comparison('match', f'matches ({how})')


# ---- the checks ----------------------------------------------------------------------------------

def celldl_check(version):
    test = 'bondgraph_celldl_test'
    if not is_bondgraph(version):
        return checks.Result(test, checks.NOT_APPLICABLE, NOT_A_BONDGRAPH)
    path = document_path(version)
    problems = celldl_problems(path, version.path('bondgraph.ttl'))
    made, generator = None, None
    if not problems:
        with tempfile.TemporaryDirectory() as out:
            try:
                report = convert(path, os.path.join(out, 'model.cellml'))
            except ConverterUnavailable:
                report = None
        if report is not None:
            made, generator = report['ok'], report.get('generator')
            problems += [f'the converter: {issue}' for issue in report['issues']] or ([] if made else
                                                                                     ['the converter made no CellML'])
    metrics = {'document': os.path.basename(path), 'converted': made, 'generator': generator}
    if problems:
        return checks.Result(test, checks.FAILED, f'{len(problems)} problem(s): {problems[0]}', metrics, details=problems)
    return checks.Result(test, checks.PASSED, 'a CellDL bond graph the editor opens'
                         + ('; the converter makes its CellML' if made else
                            ' (the converter was not run: install the CellDL bridge)'), metrics)


def reactions_check(version, load=rhea.load):
    test = 'bondgraph_reactions_test'
    if not is_bondgraph(version):
        return checks.Result(test, checks.NOT_APPLICABLE, NOT_A_BONDGRAPH)
    _, graph, model, problems = read_document(document_path(version))
    if model is None:
        return checks.Result(test, checks.FAILED, f'the document does not read: {problems[0]}', details=problems)
    found = reactions(graph, model)
    if not found:
        return checks.Result(test, checks.NOT_APPLICABLE, NO_REACTIONS)
    lines, counts = [], {'match': 0, 'warn': 0, 'fail': 0, 'not annotated': 0}
    for r in found:
        if not r.annotated:
            counts['not annotated'] += 1
            lines.append(f'{r.element}: not annotated')
            continue
        ids = [r.rhea] if r.rhea else r.parts
        entries = [load(i) for i in ids]
        uncached = [i for i, e in zip(ids, entries) if e is None]
        if uncached:
            counts['fail'] += 1
            lines.append(f'{r.element}: Rhea {", ".join(uncached)} not in the cache '
                         f'(python -m physiome_modules_testing.rhea fetch {" ".join(uncached)})')
            continue
        c = compare(r, entries)
        counts[c.status] += 1
        equation = ' + '.join(e['equation'] for e in entries)
        lines.append(f'{r.element} ~ Rhea {"+".join(ids)} ({equation}): {c.text}')
    metrics = dict(counts, reactions=len(found))
    summary = (f'{counts["match"] + counts["warn"]} of {len(found)} reactions match Rhea'
               + (f' ({counts["warn"]} with an H+ or H2O difference)' if counts['warn'] else '')
               + (f', {counts["fail"]} do not' if counts['fail'] else '')
               + (f', {counts["not annotated"]} not annotated' if counts['not annotated'] else ''))
    if counts['fail']:
        status = checks.FAILED
    elif counts['not annotated']:
        status = checks.PENDING
    else:
        status = checks.PASSED
    return checks.Result(test, status, summary, metrics, details=lines)


# ---- the document against the version's CellML -----------------------------------------------------

#: how long both models run, from the same perturbed state, and how close they must stay
CELLML_T_END, CELLML_POINTS, CELLML_RTOL = 60.0, 61, 1e-6
#: the factors the stores' initial values are moved by, in turn, so both models leave their initial state
PERTURBATION = (1.2, 0.8, 1.1, 0.9)


def _squash(name):
    return name.replace('_', '')


def state_pairs(module_states, document_states):
    '''Pairs each of the document's states (``q_<species>_<location>``, or ``q_<species>`` for a store with no
    location: a store's amount; a membrane capacitor's charge, ``q_psi_<location>``) with the version's
    (``C_<name>``, a concentration; ``q_<name>``, an amount; ``psi_<location>``): a store's species, with or without
    its location after it, is the name without its underscores. Returns
    ({document state: module state}, [document states with none], [module states with none]).'''
    by_squashed = {}
    for m in module_states:
        local = m.rsplit('.', 1)[-1]
        if local.startswith(('C_', 'q_')):
            by_squashed.setdefault(_squash(local[2:]), []).append(m)
        elif local.startswith('psi_'):
            by_squashed.setdefault('psi' + local[4:], []).append(m)
    pairs, unpaired = {}, []
    for d in document_states:
        local = d.rsplit('.', 1)[-1]
        if not local.startswith('q_') or len(local) == 2:
            unpaired.append(d)
            continue
        body = local[2:]
        species, location = body.rsplit('_', 1) if '_' in body else (body, '')
        for key in (_squash(species) + location, _squash(species)):
            found = [m for m in by_squashed.get(key, []) if m not in pairs.values()]
            if len(found) == 1:
                pairs[d] = found[0]
                break
        else:
            unpaired.append(d)
    return pairs, unpaired, [m for m in module_states if m not in pairs.values()
                             and m.rsplit('.', 1)[-1].startswith(('C_', 'q_', 'psi_'))]


def _simulate(model, initial, t_end, points):
    import myokit
    sim = myokit.Simulation(model)
    # amounts in mol are ~1e-15: the absolute tolerance follows the model's smallest state
    smallest = min((abs(x) for x in initial.values() if x), default=1.0)
    sim.set_tolerance(1e-9 * smallest, 1e-10)
    sim.set_state([initial[s.qname()] for s in model.states()])
    times = [t_end * i / (points - 1) for i in range(points)]
    log = sim.run(t_end * (1 + 1e-9), log_times=times)
    return {s.qname(): [float(x) for x in log[s.qname()]] for s in model.states()}


def compare_models(module_model, document_model, own_component, t_end=CELLML_T_END, points=CELLML_POINTS,
                   rtol=CELLML_RTOL):
    '''Runs the version's model and the document's from the same state, the version's default parameterisation with
    each paired store moved by PERTURBATION in turn (the document's by the same factor), and compares every paired state
    over time. The document's amounts are the version's concentrations times a volume, the same for every store, or
    the version's amounts in other units, by one factor for every store (a capacitor's charge its potential times a
    capacitance), read from their initial values. Returns (problems, metrics).'''
    module_states = [s.qname() for s in module_model.states() if s.qname().startswith(own_component + '.')]
    document_states = [s.qname() for s in document_model.states()]
    pairs, only_document, only_module = state_pairs(module_states, document_states)
    problems = [f'{d} is in the CellDL document but not the CellML' for d in only_document]
    problems += [f'{m.rsplit(".", 1)[-1]} is in the CellML but not the CellDL document' for m in only_module]
    m0 = {s.qname(): float(s.initial_value(True)) for s in module_model.states()}
    d0 = {s.qname(): float(s.initial_value(True)) for s in document_model.states()}
    scale = {}
    for d, m in pairs.items():
        if m0[m] == 0.0:
            problems.append(f'{m.rsplit(".", 1)[-1]} starts at 0: its scale against {d} is not known')
        else:
            scale[d] = d0[d] / m0[m]
    def kind(prefix):
        return [x for d, x in scale.items() if pairs[d].rsplit('.', 1)[-1].startswith(prefix)]
    volumes, factors = kind('C_'), kind('q_')
    if volumes and max(volumes) - min(volumes) > 1e-6 * abs(max(volumes, key=abs)):
        problems.append('the document\'s stores are not the CellML\'s initial concentrations in one volume: '
                        f'amount over concentration from {min(volumes):.6g} to {max(volumes):.6g}')
    if factors and max(factors) - min(factors) > 1e-6 * abs(max(factors, key=abs)):
        problems.append('the document\'s stores are not the CellML\'s initial amounts in one unit: '
                        f'amount over amount from {min(factors):.6g} to {max(factors):.6g}')
    metrics = {'pairs': len(pairs), 'volume': volumes[0] if volumes else None}
    if problems or not pairs:
        return problems, metrics
    m_init, d_init = dict(m0), dict(d0)
    for i, (d, m) in enumerate(sorted(pairs.items())):
        f = PERTURBATION[i % len(PERTURBATION)]
        m_init[m], d_init[d] = f * m0[m], f * d0[d]
    m_run = _simulate(module_model, m_init, t_end, points)
    d_run = _simulate(document_model, d_init, t_end, points)
    worst = {}
    for d, m in pairs.items():
        a = m_run[m]
        b = [x / scale[d] for x in d_run[d]]
        size = max(abs(x) for x in a) or 1.0
        worst[m.rsplit('.', 1)[-1]] = max(abs(x - y) for x, y in zip(a, b)) / size
    name = max(worst, key=worst.get)
    metrics.update(worst=name, worst_difference=worst[name], t_end=t_end, rtol=rtol)
    problems = [f'{n} differs by {w:.3g} of its size over {t_end:g} s (tolerance {rtol:g})'
                for n, w in sorted(worst.items(), key=lambda kv: -kv[1]) if not w <= rtol]
    return problems, metrics


def cellml_check(version, work_dir=None):
    test = 'bondgraph_cellml_test'
    if not is_bondgraph(version):
        return checks.Result(test, checks.NOT_APPLICABLE, NOT_A_BONDGRAPH)
    import myokit.formats.cellml as mc
    from physiome_modules_testing import harness
    own = tempfile.TemporaryDirectory() if work_dir is None else None
    work = work_dir or own.name
    try:
        try:
            report = convert(document_path(version), os.path.join(work, 'document.cellml'))
        except ConverterUnavailable as e:
            return checks.Result(test, checks.SKIPPED, f'not run: {e}')
        if not report['ok']:
            issues = report['issues'] or ['the converter made no CellML']
            return checks.Result(test, checks.FAILED, f'the converter makes no CellML from the document: {issues[0]}',
                                 {'generator': report.get('generator')}, details=issues)
        p = version.default_parameterisation
        model = harness.generate(version, os.path.join(work, 'module'), parameters=p.parameters(), parameterisation=p)
        quiet = io.StringIO()
        with contextlib.redirect_stdout(quiet), contextlib.redirect_stderr(quiet):
            module_model = mc.CellMLImporter().model(model[:-len('.cellml')] + '_flat.cellml')
            try:
                document_model = mc.CellMLImporter().model(os.path.join(work, 'document.cellml'))
            except Exception as e:
                return checks.Result(test, checks.FAILED, f'the CellML the converter makes from the document does not '
                                     f'load: {e}; the CellML is used', {'generator': report.get('generator')},
                                     details=[str(e)])
        problems, metrics = compare_models(module_model, document_model, f'{harness.VESSEL}_module')
        metrics['generator'] = report.get('generator')
        if not problems and not metrics['pairs']:
            return checks.Result(test, checks.PARTIAL, 'the converter makes CellML from the document, but neither '
                                 'model has a store to compare', metrics)
        if problems:
            return checks.Result(test, checks.FAILED, f'the CellDL document and the CellML differ ({len(problems)}): '
                                 f'{problems[0]}; the CellML is used', metrics, details=problems)
        return checks.Result(test, checks.PASSED, f'the CellML made from the CellDL document simulates as the '
                             f'version\'s: {metrics["pairs"]} states within {metrics["worst_difference"]:.2g} of their '
                             f'size over {metrics["t_end"]:g} s', metrics)
    finally:
        if own:
            own.cleanup()
