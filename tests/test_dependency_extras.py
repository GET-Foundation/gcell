from __future__ import annotations

import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _pyproject() -> dict:
    return tomllib.loads((ROOT / "pyproject.toml").read_text())


def test_base_dependencies_exclude_ui_notebook_viewer_and_torch_stacks():
    dependencies = set(_pyproject()["project"]["dependencies"])
    blocked = {
        "genomespy",
        "gradio",
        "jupyter",
        "jupyter-packaging",
        "nglview<4",
        "py3Dmol",
        "ruff>=0.14.13",
        "torch",
    }

    assert dependencies.isdisjoint(blocked)


def test_optional_extras_declare_heavy_interactive_surfaces():
    extras = _pyproject()["project"]["optional-dependencies"]

    assert {"genomespy", "gradio", "nglview<4", "py3Dmol"} <= set(extras["app"])
    assert {"nglview<4", "py3Dmol"} <= set(extras["viewer"])
    assert {"jupyter", "jupyter-packaging", "nglview<4", "py3Dmol"} <= set(
        extras["notebook"]
    )
    assert "ruff>=0.14.13" in extras["dev"]
    assert extras["torch"] == ["torch"]
