"""The environment variables and pytest options renamed from CAM_* / --cam-* still work under their old
names until the next release, with a FutureWarning naming the new one."""
import pytest

from physiome_modules_testing import pytest_plugin
from physiome_modules_testing.paths import ENV_LIBRARIES, ENV_ROOT, OLD_ENV, env_setting, getenv, resolve


def test_new_name_is_read_without_a_warning(recwarn):
    assert env_setting(ENV_ROOT, {ENV_ROOT: '/repo'}) == ('/repo', ENV_ROOT)
    assert not [w for w in recwarn if issubclass(w.category, FutureWarning)]


@pytest.mark.parametrize('name', sorted(OLD_ENV))
def test_old_name_is_read_with_a_warning(name):
    with pytest.warns(FutureWarning, match=f'{OLD_ENV[name]} is deprecated.*{name}'):
        assert getenv(name, {OLD_ENV[name]: 'x'}) == 'x'


def test_new_name_wins_over_the_old(recwarn):
    assert getenv(ENV_ROOT, {ENV_ROOT: 'new', OLD_ENV[ENV_ROOT]: 'old'}) == 'new'
    assert not [w for w in recwarn if issubclass(w.category, FutureWarning)]


def test_resolve_reads_the_old_names_and_says_so(tmp_path):
    lib = tmp_path / 'lib' / 'modules'
    lib.mkdir(parents=True)
    with pytest.warns(FutureWarning):
        r = resolve(cwd=str(tmp_path), environ={OLD_ENV[ENV_ROOT]: str(tmp_path),
                                                OLD_ENV[ENV_LIBRARIES]: str(lib)})
    assert r.repo_root == str(tmp_path)
    assert list(r.extra_library_dirs) == [str(lib)]
    assert r.source == {'repo_root': 'CAM_REPO_ROOT', 'extra_library_dirs': 'CAM_MODULE_LIBRARY_DIRS'}


class _Config:
    """The parts of a pytest Config the plugin's option lookup uses."""

    def __init__(self, options):
        self.options, self.warned = options, []

    def getoption(self, name):
        return self.options.get(name)

    def issue_config_time_warning(self, warning, stacklevel):
        self.warned.append(warning)


def test_new_option_is_read_without_a_warning():
    config = _Config({'--pm-root': 'r', '--cam-root': 'old'})
    assert pytest_plugin._option(config, '--pm-root') == 'r'
    assert config.warned == []


@pytest.mark.parametrize('old, new', sorted(pytest_plugin.OLD_OPTIONS.items()))
def test_old_option_is_read_with_a_warning(old, new):
    config = _Config({old: ['x']})
    assert pytest_plugin._option(config, new) == ['x']
    assert len(config.warned) == 1 and isinstance(config.warned[0], FutureWarning)
    assert old in str(config.warned[0]) and new in str(config.warned[0])
