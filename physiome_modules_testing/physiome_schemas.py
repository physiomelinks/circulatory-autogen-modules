"""The physiome_schemas version this package checks module files against.

data/physiome_schemas/ holds the schemas of one tagged physiome_schemas release, named in its pin.json.
To move to a newer release:

    python -m physiome_modules_testing.physiome_schemas update v0.2.0

which copies that tag's schemas/*.schema.json here and writes its tag and commit into pin.json.
"""
import argparse
import glob
import json
import os
import shutil
import subprocess
import tempfile

from physiome_modules_testing.paths import PACKAGE_DIR

SCHEMAS_DIR = os.path.join(PACKAGE_DIR, 'data', 'physiome_schemas')
PIN_PATH = os.path.join(SCHEMAS_DIR, 'pin.json')


def pin():
    '''{"repository", "tag", "commit"} of the physiome_schemas release in use.'''
    with open(PIN_PATH) as f:
        return json.load(f)


def schema_names():
    return sorted(os.path.basename(p) for p in glob.glob(os.path.join(SCHEMAS_DIR, '*.schema.json')))


def schema(name):
    '''The pinned schema `name` (e.g. "module_config.schema.json") as a dict.'''
    with open(os.path.join(SCHEMAS_DIR, name)) as f:
        return json.load(f)


def update(tag, repository=None):
    '''Replace the schemas with those of physiome_schemas `tag` and pin it.'''
    repository = repository or pin()['repository']
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(['git', 'clone', '--quiet', '--depth', '1', '--branch', tag, repository, tmp], check=True)
        commit = subprocess.run(['git', '-C', tmp, 'rev-parse', 'HEAD'], check=True, capture_output=True,
                                text=True).stdout.strip()
        for old in glob.glob(os.path.join(SCHEMAS_DIR, '*.schema.json')):
            os.remove(old)
        for new in glob.glob(os.path.join(tmp, 'schemas', '*.schema.json')):
            shutil.copy(new, SCHEMAS_DIR)
    with open(PIN_PATH, 'w') as f:
        json.dump({'repository': repository, 'tag': tag, 'commit': commit}, f, indent=2)
        f.write('\n')
    return commit


def main(argv=None):
    parser = argparse.ArgumentParser(prog='python -m physiome_modules_testing.physiome_schemas', description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='command')
    up = sub.add_parser('update', help='pin another physiome_schemas tag')
    up.add_argument('tag')
    args = parser.parse_args(argv)
    if args.command == 'update':
        print(f'physiome_schemas {args.tag} ({update(args.tag)}): {", ".join(schema_names())}')
    else:
        p = pin()
        print(f'physiome_schemas {p["tag"]} ({p["commit"]}): {", ".join(schema_names())}')


if __name__ == '__main__':
    main()
