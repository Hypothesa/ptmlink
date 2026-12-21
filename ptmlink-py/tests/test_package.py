"""The package surface: the version, the docstrings of every public name, and the type stubs that describe them."""

from __future__ import annotations

import ast
import tomllib

import pytest

import ptmlink

PACKAGE = ptmlink.__file__


def test_version_is_the_version_in_cargo_toml(repo_root):
    cargo = tomllib.loads((repo_root / "ptmlink-py" / "Cargo.toml").read_text(encoding="utf-8"))
    assert ptmlink.__version__ == cargo["package"]["version"]


@pytest.mark.parametrize("name", ptmlink.__all__)
def test_public_name_has_a_docstring(name):
    obj = getattr(ptmlink, name)
    if isinstance(obj, str):  # __version__: a value, documented by the package docstring and the version test
        assert obj
        return
    assert (obj.__doc__ or "").strip(), f"{name} has no docstring"


def test_all_lists_only_names_the_package_defines():
    for name in ptmlink.__all__:
        assert hasattr(ptmlink, name), name
    assert len(ptmlink.__all__) == len(set(ptmlink.__all__))


def stub_names(path) -> set[str]:
    tree = ast.parse(path.read_text(encoding="utf-8"))
    names: set[str] = set()
    for node in tree.body:
        if isinstance(node, (ast.ClassDef, ast.FunctionDef)):
            names.add(node.name)
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            names.add(node.target.id)
        elif isinstance(node, ast.Assign):
            names.update(t.id for t in node.targets if isinstance(t, ast.Name))
    return names


def test_stub_declares_every_public_name():
    from pathlib import Path

    stub = Path(PACKAGE).with_suffix(".pyi")
    assert stub.is_file()
    missing = set(ptmlink.__all__) - stub_names(stub)
    assert not missing, f"not declared in {stub.name}: {sorted(missing)}"


def test_package_is_marked_typed():
    from pathlib import Path

    assert (Path(PACKAGE).parent / "py.typed").is_file()
