"""Consumer-local scratch; exported reference directories remain immutable."""
import pytest

# Preserve assertion context when a shared fixture comparison fails.
pytest.register_assert_rewrite("_checks", "_capillary", "_profiles", "_resident", "_modal")


@pytest.fixture(scope='session')
def ppt_cache(tmp_path_factory):
    # Only the filesystem location changes; physical table parameters stay exact.
    return str(tmp_path_factory.mktemp('ppt-cache'))
