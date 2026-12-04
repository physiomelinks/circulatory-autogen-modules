"""The pinned physiome_schemas release (physiome_modules_testing/data/physiome_schemas) and its update command."""
import json
import os
import subprocess
import urllib.error
import urllib.request

import pytest

from physiome_modules_testing import physiome_schemas

NAMES = ['module_array.schema.json', 'module_config.schema.json', 'parameters.schema.json']


def test_the_pinned_schemas_are_physiome_schemas():
    pin = physiome_schemas.pin()
    assert pin['repository'] == 'https://github.com/physiomelinks/physiome_schemas'
    assert pin['tag'].startswith('v') and len(pin['commit']) == 40
    assert physiome_schemas.schema_names() == NAMES
    for name in NAMES:
        assert physiome_schemas.schema(name)['$id'] == f'{pin["repository"]}/schemas/{name}'


def test_the_copy_matches_the_pinned_commit():
    '''Each schema equals the file at the pinned commit on GitHub (skipped offline).'''
    pin = physiome_schemas.pin()
    raw = pin['repository'].replace('https://github.com/', 'https://raw.githubusercontent.com/')
    for name in NAMES:
        try:
            with urllib.request.urlopen(f'{raw}/{pin["commit"]}/schemas/{name}', timeout=20) as r:
                remote = json.load(r)
        except (urllib.error.URLError, TimeoutError) as e:
            pytest.skip(f'GitHub not reachable: {e}')
        assert physiome_schemas.schema(name) == remote, f'{name} differs from physiome_schemas {pin["tag"]}'


def _git(cwd, *args):
    return subprocess.run(['git', '-C', str(cwd), *args], check=True, capture_output=True, text=True).stdout.strip()


def test_update_copies_a_tag_and_pins_it(tmp_path, monkeypatch):
    repo = tmp_path / 'physiome_schemas'
    (repo / 'schemas').mkdir(parents=True)
    (repo / 'schemas' / 'module_config.schema.json').write_text('{"title": "new"}')
    _git(repo, 'init', '-q')
    _git(repo, 'add', '.')
    _git(repo, '-c', 'user.name=t', '-c', 'user.email=t@t', 'commit', '-qm', 'v9')
    _git(repo, 'tag', 'v9.0.0')
    commit = _git(repo, 'rev-parse', 'HEAD')

    pinned = tmp_path / 'pinned'
    pinned.mkdir()
    (pinned / 'parameters.schema.json').write_text('{}')     # a schema the new tag no longer has goes
    monkeypatch.setattr(physiome_schemas, 'SCHEMAS_DIR', str(pinned))
    monkeypatch.setattr(physiome_schemas, 'PIN_PATH', str(pinned / 'pin.json'))

    assert physiome_schemas.update('v9.0.0', repository=f'file://{repo}') == commit
    assert physiome_schemas.schema_names() == ['module_config.schema.json']
    assert physiome_schemas.schema('module_config.schema.json') == {'title': 'new'}
    assert physiome_schemas.pin() == {'repository': f'file://{repo}', 'tag': 'v9.0.0', 'commit': commit}
    assert os.listdir(pinned) and 'parameters.schema.json' not in os.listdir(pinned)
