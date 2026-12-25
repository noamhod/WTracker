import pytest

from .oldcode import ensure_root, have_legacy


def pytest_collection_modifyitems(config, items):
    """Tests marked `root` need PyROOT (the old library imports it): skip them when it cannot be found."""
    if not have_legacy():
        return
    if any("root" in item.keywords for item in items) and not ensure_root():
        skip = pytest.mark.skip(reason="PyROOT not found")
        for item in items:
            if "root" in item.keywords:
                item.add_marker(skip)
