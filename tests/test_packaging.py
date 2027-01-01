"""Tests for PyPI and Bioconda packaging verification."""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))


def _load_verify_packaging():
    """Load packaging/verify_packaging.py without colliding with PyPI's `packaging` library."""
    mod_name = "um_verify_packaging_test"
    if mod_name in sys.modules:
        return sys.modules[mod_name]
    path = REPO_ROOT / "packaging" / "verify_packaging.py"
    spec = importlib.util.spec_from_file_location(mod_name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[mod_name] = mod
    spec.loader.exec_module(mod)
    return mod


def test_pyproject_metadata_and_r_scripts():
    vp = _load_verify_packaging()
    audit = vp.audit_pyproject(REPO_ROOT)
    assert audit["name"] == "unclassified-meta"
    assert audit["version"] == "0.1.0"
    assert audit["entry_point"] == "unclassified_meta.cli:main"
    assert audit["r_scripts_in_src"] == ["aldex2.R", "ancombc2.R", "batch.R", "linda.R", "maaslin3.R"]
    assert audit["license_file_exists"] is True
    assert audit["readme_exists"] is True


def test_wheel_and_sdist_bundle_r_scripts_and_install_cleanly(tmp_path):
    vp = _load_verify_packaging()
    res = vp.verify_sdist_and_wheel(REPO_ROOT, work_dir=tmp_path)
    expected_r = ["aldex2.R", "ancombc2.R", "batch.R", "linda.R", "maaslin3.R"]
    assert res["sdist_r_scripts"] == expected_r
    assert res["wheel_r_scripts"] == expected_r
    assert res["sdist_to_wheel_roundtrip_ok"] is True
    assert res["wheel_python_module_count"] >= 35
    assert res["isolated_venv_cli_version"] == "0.1.0"
    assert res["isolated_venv_help_bytes"] > 1000
    assert res["isolated_venv_config_full_ok"] is True
    assert res["isolated_target_r_scripts"] == expected_r
    assert res["isolated_target_help_ok"] is True


def test_bioconda_recipe_schema_and_alignment():
    vp = _load_verify_packaging()
    meta_path = REPO_ROOT / "packaging" / "bioconda" / "meta.yaml"
    build_sh_path = REPO_ROOT / "packaging" / "bioconda" / "build.sh"
    assert meta_path.is_file()
    assert build_sh_path.is_file()

    rendered = vp.render_bioconda_meta(meta_path)
    for sec in ("package", "source", "build", "requirements", "test", "about", "extra"):
        assert sec in rendered

    info = vp.verify_bioconda_recipe(REPO_ROOT)
    assert info["meta_yaml_valid"] is True
    assert info["build_sh_syntax_ok"] is True
    assert info["package_name"] == "unclassified-meta"
    assert info["rust_msrv"] == "1.86"
    assert info["native_helpers_in_build_sh"] == ["um-em", "um-fragments", "um-paf"]

    container_info = vp.audit_container_alignment(REPO_ROOT)
    assert container_info["def_exists"] is True
    assert container_info["verifies_all_native_helpers"] is True
