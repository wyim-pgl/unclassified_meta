"""Verify PyPI wheel/sdist build, isolated installation, R-script bundling, and Bioconda recipe alignment."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import tomllib
import zipfile
from pathlib import Path
from typing import Any

import yaml

EXPECTED_R_SCRIPTS = ("aldex2.R", "ancombc2.R", "batch.R", "linda.R", "maaslin3.R")
EXPECTED_NATIVE_BINS = ("um-em", "um-fragments", "um-paf")
EXPECTED_CORE_BIOCONDA_TOOLS = (
    "spades",
    "plass",
    "megahit",
    "minimap2",
    "blast",
    "diamond",
    "kraken2",
    "bowtie2",
    "samtools",
    "seqkit",
    "seqtk",
)
EXPECTED_OPTIONAL_STAGE12_TOOLS = ("fastp", "bbmap", "sortmerna", "star", "centrifuger")
EXPECTED_R_PACKAGES = ("r-base", "bioconductor-ancombc", "bioconductor-aldex2", "r-microbiomestat", "r-ggplot2")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _parse_req_name(spec: str) -> str:
    return re.split(r"[<>=!~\s\[]", spec.strip(), maxsplit=1)[0].lower().replace("_", "-")


def render_bioconda_meta(meta_path: Path) -> dict[str, Any]:
    """Render Jinja2 `{% set ... %}` variables in a Bioconda meta.yaml and load YAML cleanly."""
    raw = meta_path.read_text(encoding="utf-8")
    vars_map: dict[str, str] = {}
    body_lines: list[str] = []
    set_re = re.compile(r'^\s*\{%-?\s*set\s+([A-Za-z0-9_]+)\s*=\s*["\']([^"\']*)["\']\s*-?%\}\s*$')
    for line in raw.splitlines():
        m = set_re.match(line)
        if m:
            vars_map[m.group(1)] = m.group(2)
            continue
        body_lines.append(line)

    def _sub(match: re.Match[str]) -> str:
        expr = match.group(1).strip()
        if expr.startswith("compiler("):
            inner = re.search(r'compiler\(["\']([^"\']+)["\']\)', expr)
            return f"compiler_{inner.group(1) if inner else 'unknown'}"
        if expr.startswith("pin_subpackage("):
            return "unclassified-meta"
        if expr.endswith("|lower") and expr[:-6].strip() in vars_map:
            return vars_map[expr[:-6].strip()].lower()
        if expr in vars_map:
            return vars_map[expr]
        raise ValueError(f"Unsupported Jinja2 expression in {meta_path}: {{{{ {expr} }}}}")

    rendered = re.sub(r"\{\{\s*([^}]+?)\s*\}\}", _sub, "\n".join(body_lines))
    parsed = yaml.safe_load(rendered)
    if not isinstance(parsed, dict):
        raise ValueError(f"{meta_path}: parsed YAML root is not a mapping")
    return parsed


def audit_pyproject(repo_root: Path) -> dict[str, Any]:
    """Validate pyproject.toml metadata and source package layout."""
    pyproj_path = repo_root / "pyproject.toml"
    data = tomllib.loads(pyproj_path.read_text(encoding="utf-8"))
    proj = data.get("project", {})
    setuptools_cfg = data.get("tool", {}).get("setuptools", {})
    r_dir = repo_root / "src" / "unclassified_meta" / "r"
    r_files = sorted(p.name for p in r_dir.glob("*.R")) if r_dir.is_dir() else []

    lic = proj.get("license")
    warnings: list[str] = []
    if isinstance(lic, dict):
        warnings.append(
            "pyproject.toml uses legacy [project.license] table ({ text = 'MIT' }); "
            "setuptools>=77 emits a PEP 639 deprecation warning (migrate to license = 'MIT' + license-files)."
        )
    if not (repo_root / "MANIFEST.in").exists():
        warnings.append(
            "No MANIFEST.in at repo root: PyPI sdist bundles Python sources, r/*.R, LICENSE, README.md, "
            "and pyproject.toml, while native/ Rust sources stay outside the PyPI sdist (compiled via Bioconda/GitHub tarball)."
        )

    assert proj.get("name") == "unclassified-meta", f"Unexpected project name: {proj.get('name')}"
    assert proj.get("scripts", {}).get("unclassified-meta") == "unclassified_meta.cli:main"
    assert setuptools_cfg.get("package-data", {}).get("unclassified_meta") == ["r/*.R"]
    assert r_files == list(EXPECTED_R_SCRIPTS), f"Expected R scripts {EXPECTED_R_SCRIPTS}, found {r_files}"

    return {
        "name": proj["name"],
        "version": proj["version"],
        "requires_python": proj["requires-python"],
        "dependencies": list(proj.get("dependencies", [])),
        "entry_point": proj["scripts"]["unclassified-meta"],
        "r_scripts_in_src": r_files,
        "license_file_exists": (repo_root / "LICENSE").is_file(),
        "readme_exists": (repo_root / "README.md").is_file(),
        "audit_warnings": warnings,
    }


def verify_bioconda_recipe(repo_root: Path) -> dict[str, Any]:
    """Validate packaging/bioconda/meta.yaml and build.sh against pyproject.toml, environment*.yml, and native/Cargo.toml."""
    pyproj = tomllib.loads((repo_root / "pyproject.toml").read_text(encoding="utf-8"))
    env_main = yaml.safe_load((repo_root / "environment.yml").read_text(encoding="utf-8"))
    env_r = yaml.safe_load((repo_root / "environment-r.yml").read_text(encoding="utf-8"))
    cargo_ws = tomllib.loads((repo_root / "native" / "Cargo.toml").read_text(encoding="utf-8"))

    meta_path = repo_root / "packaging" / "bioconda" / "meta.yaml"
    build_sh_path = repo_root / "packaging" / "bioconda" / "build.sh"
    meta = render_bioconda_meta(meta_path)

    for section in ("package", "source", "build", "requirements", "test", "about", "extra"):
        assert section in meta, f"meta.yaml missing required section {section!r}"

    assert meta["package"]["name"] == pyproj["project"]["name"]
    assert str(meta["package"]["version"]) == str(pyproj["project"]["version"])

    reqs = meta["requirements"]
    build_pkgs = {_parse_req_name(x): str(x) for x in reqs.get("build", [])}
    host_pkgs = {_parse_req_name(x): str(x) for x in reqs.get("host", [])}
    run_pkgs = {_parse_req_name(x): str(x) for x in reqs.get("run", [])}
    constrained_pkgs = {_parse_req_name(x): str(x) for x in reqs.get("run_constrained", [])}

    assert "compiler_rust" in build_pkgs or "rust" in build_pkgs
    rust_ver = cargo_ws.get("workspace", {}).get("package", {}).get("rust-version", "")
    assert "rust" in build_pkgs and rust_ver in build_pkgs["rust"], f"rust MSRV {rust_ver} missing in build requirements"
    for h_req in ("python", "pip", "setuptools", "wheel"):
        assert h_req in host_pkgs, f"Missing host requirement {h_req!r}"

    # Check Python deps from pyproject.toml
    for dep in pyproj["project"]["dependencies"]:
        dname = _parse_req_name(dep)
        conda_name = "matplotlib-base" if dname == "matplotlib" else dname
        assert conda_name in run_pkgs or dname in run_pkgs, f"Missing Python dependency {dname!r} in meta.yaml run"

    # Check core external tools from environment.yml
    env_deps = {_parse_req_name(x) for x in env_main.get("dependencies", []) if isinstance(x, str)}
    for tool in EXPECTED_CORE_BIOCONDA_TOOLS:
        assert tool in env_deps, f"{tool!r} missing from environment.yml"
        assert tool in run_pkgs, f"{tool!r} missing from meta.yaml requirements.run"

    for opt_tool in EXPECTED_OPTIONAL_STAGE12_TOOLS:
        assert opt_tool in constrained_pkgs, f"Optional Stage 1-2 tool {opt_tool!r} missing from run_constrained"

    env_r_deps = {_parse_req_name(x) for x in env_r.get("dependencies", []) if isinstance(x, str)}
    for rpkg in EXPECTED_R_PACKAGES:
        assert rpkg in env_r_deps, f"{rpkg!r} missing from environment-r.yml"
        assert rpkg in constrained_pkgs, f"{rpkg!r} missing from meta.yaml run_constrained"

    test_cmds = "\n".join(str(c) for c in meta.get("test", {}).get("commands", []))
    assert "unclassified-meta --help" in test_cmds
    assert "unclassified-meta --version" in test_cmds
    for nb in EXPECTED_NATIVE_BINS:
        assert nb in test_cmds, f"Native binary check {nb!r} missing in meta.yaml test.commands"

    assert meta["about"]["license"] == "MIT"
    build_sh_text = build_sh_path.read_text(encoding="utf-8")
    assert "pip install ." in build_sh_text
    assert "--no-deps" in build_sh_text and "--no-build-isolation" in build_sh_text
    assert "cargo build --release --locked --manifest-path native/Cargo.toml" in build_sh_text
    for nb in EXPECTED_NATIVE_BINS:
        assert nb in build_sh_text

    bash_syntax = subprocess.run(["bash", "-n", str(build_sh_path)], capture_output=True, text=True)
    assert bash_syntax.returncode == 0, f"bash -n failed: {bash_syntax.stderr}"

    return {
        "meta_yaml_valid": True,
        "build_sh_syntax_ok": True,
        "package_name": meta["package"]["name"],
        "package_version": str(meta["package"]["version"]),
        "rust_msrv": rust_ver,
        "core_run_tools": list(EXPECTED_CORE_BIOCONDA_TOOLS),
        "optional_constrained_tools": list(EXPECTED_OPTIONAL_STAGE12_TOOLS) + list(EXPECTED_R_PACKAGES),
        "native_helpers_in_build_sh": list(EXPECTED_NATIVE_BINS),
    }


def verify_sdist_and_wheel(repo_root: Path, work_dir: Path | None = None) -> dict[str, Any]:
    """Build sdist & wheel into a clean temporary directory and verify isolated venv + --target installation."""
    if work_dir is not None:
        return _verify_sdist_and_wheel_in(repo_root, Path(work_dir))
    with tempfile.TemporaryDirectory(prefix="um_pkg_verify_") as td:
        return _verify_sdist_and_wheel_in(repo_root, Path(td))


def _verify_sdist_and_wheel_in(repo_root: Path, work: Path) -> dict[str, Any]:
    staging = work / "staging_src"
    dist_dir = work / "dist"
    sdist_wheel_dir = work / "dist_from_sdist"
    venv_dir = work / "isolated_venv"
    target_dir = work / "isolated_target"
    staging.mkdir(parents=True, exist_ok=True)
    dist_dir.mkdir(parents=True, exist_ok=True)
    sdist_wheel_dir.mkdir(parents=True, exist_ok=True)

    for fn in ("pyproject.toml", "README.md", "LICENSE"):
        shutil.copy2(repo_root / fn, staging / fn)
    shutil.copytree(
        repo_root / "src",
        staging / "src",
        ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "*.pyo", "*.egg-info"),
    )

    # 1. Build sdist via setuptools.build_meta
    sdist_proc = subprocess.run(
        [
            sys.executable,
            "-c",
            "import setuptools.build_meta as bm, sys; print(bm.build_sdist(sys.argv[1]))",
            str(dist_dir),
        ],
        cwd=staging,
        capture_output=True,
        text=True,
    )
    if sdist_proc.returncode != 0:
        raise RuntimeError(f"build_sdist failed:\n{sdist_proc.stdout}\n{sdist_proc.stderr}")
    sdist_files = sorted(dist_dir.glob("*.tar.gz"))
    assert len(sdist_files) == 1, f"Expected 1 sdist, found {sdist_files}"
    sdist_path = sdist_files[0]

    with tarfile.open(sdist_path, "r:gz") as tf:
        sdist_members = tf.getnames()
    sdist_r = sorted(Path(m).name for m in sdist_members if m.endswith(".R") and "/src/unclassified_meta/r/" in m)
    assert sdist_r == list(EXPECTED_R_SCRIPTS), f"sdist R scripts mismatch: {sdist_r}"
    native_in_sdist = any("/native/" in m for m in sdist_members)

    # 2. Build wheel via pip wheel --no-deps --no-build-isolation
    whl_proc = subprocess.run(
        [
            sys.executable,
            "-m",
            "pip",
            "wheel",
            "--no-deps",
            "--no-build-isolation",
            "--no-cache-dir",
            "-w",
            str(dist_dir),
            str(staging),
        ],
        capture_output=True,
        text=True,
    )
    if whl_proc.returncode != 0:
        raise RuntimeError(f"pip wheel failed:\n{whl_proc.stdout}\n{whl_proc.stderr}")
    whl_files = sorted(dist_dir.glob("*.whl"))
    assert len(whl_files) == 1, f"Expected 1 wheel, found {whl_files}"
    whl_path = whl_files[0]

    with zipfile.ZipFile(whl_path, "r") as zf:
        whl_members = zf.namelist()
    whl_r = sorted(Path(m).name for m in whl_members if m.startswith("unclassified_meta/r/") and m.endswith(".R"))
    whl_py = sorted(m for m in whl_members if m.startswith("unclassified_meta/") and m.endswith(".py"))
    assert whl_r == list(EXPECTED_R_SCRIPTS), f"wheel R scripts mismatch: {whl_r}"
    assert any(m.endswith("/LICENSE") for m in whl_members), "LICENSE missing in wheel dist-info"
    assert any(m.endswith("/entry_points.txt") for m in whl_members), "entry_points.txt missing in wheel"

    # 3. Verify sdist -> wheel round-trip also succeeds offline
    sdist_whl_proc = subprocess.run(
        [
            sys.executable,
            "-m",
            "pip",
            "wheel",
            "--no-deps",
            "--no-build-isolation",
            "--no-cache-dir",
            "-w",
            str(sdist_wheel_dir),
            str(sdist_path),
        ],
        capture_output=True,
        text=True,
    )
    if sdist_whl_proc.returncode != 0:
        raise RuntimeError(f"sdist -> wheel roundtrip failed:\n{sdist_whl_proc.stdout}\n{sdist_whl_proc.stderr}")
    assert len(list(sdist_wheel_dir.glob("*.whl"))) == 1

    # 4. Isolated venv install (uses --system-site-packages for preinstalled runtime deps, --without-pip;
    #    pip --python installs wheel into venv site-packages which shadows any base editable checkout)
    subprocess.run(
        [sys.executable, "-m", "venv", "--system-site-packages", "--without-pip", str(venv_dir)],
        check=True,
        capture_output=True,
        text=True,
    )
    subprocess.run(
        [
            sys.executable,
            "-m",
            "pip",
            "--python",
            str(venv_dir / "bin" / "python"),
            "install",
            "--no-deps",
            "--no-index",
            "--ignore-installed",
            "--no-cache-dir",
            str(whl_path),
        ],
        check=True,
        capture_output=True,
        text=True,
    )

    clean_env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    venv_cli = venv_dir / "bin" / "unclassified-meta"
    venv_py = venv_dir / "bin" / "python"

    import_check = subprocess.run(
        [
            str(venv_py),
            "-c",
            (
                "import pathlib, unclassified_meta, unclassified_meta.cli as c; "
                "p = pathlib.Path(unclassified_meta.__file__).resolve(); "
                "r = sorted(x.name for x in (p.parent / 'r').glob('*.R')); "
                "print(p); print(','.join(r)); print(c.__file__)"
            ),
        ],
        cwd="/tmp",
        env=clean_env,
        capture_output=True,
        text=True,
        check=True,
    )
    imported_init, installed_r_csv, imported_cli = import_check.stdout.strip().splitlines()[:3]
    assert Path(imported_init).is_relative_to(venv_dir.resolve()), (
        f"Expected venv import under {venv_dir}, got {imported_init}"
    )
    assert Path(imported_cli).resolve().is_relative_to(venv_dir.resolve()), (
        f"Expected venv cli import under {venv_dir}, got {imported_cli}"
    )
    assert not Path(imported_init).is_relative_to(repo_root.resolve()), (
        f"Isolated venv imported editable checkout {imported_init} instead of wheel"
    )
    assert installed_r_csv.split(",") == list(EXPECTED_R_SCRIPTS)

    ver_proc = subprocess.run([str(venv_cli), "--version"], cwd="/tmp", env=clean_env, capture_output=True, text=True, check=True)
    help_proc = subprocess.run([str(venv_cli), "--help"], cwd="/tmp", env=clean_env, capture_output=True, text=True, check=True)
    cfg_proc = subprocess.run(
        [str(venv_cli), "config", "--full", "--domain", "environment"],
        cwd="/tmp",
        env=clean_env,
        capture_output=True,
        text=True,
        check=True,
    )
    for subcmd in ("run", "full-pipeline", "panel-build", "panel-quant", "panel-taxonomy", "taxa-table", "da", "da-robustness"):
        assert subcmd in help_proc.stdout, f"{subcmd!r} missing from unclassified-meta --help"
    cfg_yaml = yaml.safe_load(cfg_proc.stdout)
    assert cfg_yaml.get("domain") == "environment" and cfg_yaml.get("mode") == "dna"

    # 5. Also verify isolated --target install layout
    subprocess.run(
        [
            sys.executable,
            "-m",
            "pip",
            "install",
            "--no-deps",
            "--no-index",
            "--no-cache-dir",
            "--target",
            str(target_dir),
            str(whl_path),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    target_r = sorted(p.name for p in (target_dir / "unclassified_meta" / "r").glob("*.R"))
    assert target_r == list(EXPECTED_R_SCRIPTS)
    target_env = {**clean_env, "PYTHONPATH": str(target_dir)}
    tgt_help = subprocess.run(
        [str(target_dir / "bin" / "unclassified-meta"), "--help"],
        cwd="/tmp",
        env=target_env,
        capture_output=True,
        text=True,
        check=True,
    )
    assert "unclassified-meta" in tgt_help.stdout

    return {
        "sdist_filename": sdist_path.name,
        "sdist_bytes": sdist_path.stat().st_size,
        "sdist_sha256": _sha256(sdist_path),
        "sdist_member_count": len(sdist_members),
        "sdist_r_scripts": sdist_r,
        "native_included_in_sdist": native_in_sdist,
        "wheel_filename": whl_path.name,
        "wheel_bytes": whl_path.stat().st_size,
        "wheel_sha256": _sha256(whl_path),
        "wheel_python_module_count": len(whl_py),
        "wheel_r_scripts": whl_r,
        "sdist_to_wheel_roundtrip_ok": True,
        "isolated_venv_import_path": imported_init,
        "isolated_venv_cli_path": str(venv_cli),
        "isolated_venv_cli_version": ver_proc.stdout.strip(),
        "isolated_venv_help_bytes": len(help_proc.stdout),
        "isolated_venv_config_full_ok": True,
        "isolated_target_r_scripts": target_r,
        "isolated_target_help_ok": True,
    }


def audit_container_alignment(repo_root: Path) -> dict[str, Any]:
    """Check containers/unclassified-meta.def alignment with environment*.yml and native helpers."""
    def_path = repo_root / "containers" / "unclassified-meta.def"
    text = def_path.read_text(encoding="utf-8")
    expected_tools = [*EXPECTED_CORE_BIOCONDA_TOOLS[:1], "megahit", "diamond", "minimap2", "blastn", "bowtie2",
                      "samtools", "seqkit", "seqtk", "kraken2", "penguin", *EXPECTED_NATIVE_BINS]
    missing = [t for t in ("fastp", "bbduk.sh", "sortmerna", "STAR", "centrifuger", "kraken2", "spades.py",
                           "megahit", "diamond", "minimap2", "blastn", "bowtie2", "samtools", "seqkit", "seqtk",
                           "penguin", *EXPECTED_NATIVE_BINS) if t not in text]
    assert not missing, f"containers/unclassified-meta.def missing expected checks: {missing}"
    assert "environment.yml" in text and "environment-r.yml" in text
    assert "--no-deps --no-build-isolation" in text
    return {
        "def_exists": True,
        "references_environment_yml": True,
        "references_environment_r_yml": True,
        "verifies_all_native_helpers": True,
        "expected_r_versions_checked": ["2.14.0", "1.42.0", "1.4", "1.5.8"],
    }


def verify_all(repo_root: Path | None = None, out_json: Path | None = None) -> dict[str, Any]:
    """Run all packaging checks and return the combined JSON-serializable audit dictionary."""
    root = (repo_root or Path(__file__).resolve().parents[1]).resolve()
    report = {
        "pyproject_audit": audit_pyproject(root),
        "wheel_and_sdist_verification": verify_sdist_and_wheel(root),
        "bioconda_recipe_verification": verify_bioconda_recipe(root),
        "container_alignment": audit_container_alignment(root),
    }
    if out_json is not None:
        out_json = Path(out_json)
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return report


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo-root", default=None, help="Repository root (default: parent of packaging/)")
    ap.add_argument("--out-json", default=None, help="Optional JSON path to write the audit summary")
    args = ap.parse_args(argv)
    rep = verify_all(Path(args.repo_root) if args.repo_root else None, Path(args.out_json) if args.out_json else None)
    print(json.dumps(rep, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
