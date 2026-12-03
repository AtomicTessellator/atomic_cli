import importlib
import pkgutil
import sys
from importlib.metadata import entry_points

import pytest

import atomict

MODULES = sorted(m.name for m in pkgutil.walk_packages(atomict.__path__, "atomict."))


@pytest.mark.parametrize("module", MODULES)
def test_module_imports(module):
    importlib.import_module(module)


def test_tess_entry_point(monkeypatch):
    (tess,) = entry_points(group="console_scripts", name="tess")
    monkeypatch.setattr(sys, "argv", ["tess", "--help"])
    with pytest.raises(SystemExit) as exc:
        tess.load()()
    assert exc.value.code == 0
