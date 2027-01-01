"""Generation manifests: a producing step writes its files first and a manifest with the sha256 of every file
last; a consuming step verifies the manifest before it reads anything. An interrupted or partly replaced
generation therefore has no valid manifest and is never used.

Producers: every command that writes an output folder seals it with MANIFEST.json (`manifest.begin` first,
`manifest.seal` last; `download-refs` writes one manifest in each reference folder). `panel-quant` seals with
`manifest.seal` under the name provenance.json. `panel-build` writes its provenance.json itself, with the same
checks (panel.verify_panel raises StepError, not ManifestError).
Consumers: every step that reads the folder of another step verifies its seal first, for example panel-build
(run), panel-quant (panel), taxa-table --merge-panel, da and bleed-floor (quant / taxa tables), detection (taxa
tables; bleed-floor with --bleed-floor), run (references), download-refs (reuse of an earlier download).
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import stat
import time
from pathlib import Path

NAME = "MANIFEST.json"
MARKER = ".unclassified_meta_generation"        # written FIRST by every producer; a folder with it needs a seal

# files of a finished `run` that later steps read
RUN_ARTIFACTS = ("contigs/contigs.fa", "tables/contig_category.tsv", "tables/contig_counts.tsv",
                 "tables/input_summary.tsv", "tables/read_category_by_sample.tsv", "tables/reference_by_sample.tsv",
                 "tables/marker_cross_check.tsv",
                 "config.used.yaml", "references.used.json")


class ManifestError(ValueError):
    pass


def _changed_label(folder: Path, rel: str) -> str:
    """A sealed file as named in an error: a deleted file is marked, so it is not taken for an edited one."""
    return rel if (folder / rel).exists() else f"{rel}: missing"


def RUN_ARTIFACTS_PRESENT(run_dir: str | Path) -> list[str]:
    """The run artifacts that exist (a run without contigs has no contig tables)."""
    return [f for f in RUN_ARTIFACTS if (Path(run_dir) / f).exists()]


_SHA256_CACHE_MIN_BYTES = 1_048_576
_SHA256_CACHE_MAX_ENTRIES = 4096
_SHA256_CACHE: dict[tuple[str, int, int, int, int, int], str] = {}


def sha256(path: str | Path) -> str:
    p = Path(path)
    with open(p, "rb") as fh:
        st = os.fstat(fh.fileno())
        cache_key: tuple[str, int, int, int, int, int] | None = None
        if stat.S_ISREG(st.st_mode) and st.st_size >= _SHA256_CACHE_MIN_BYTES:
            cache_key = (
                str(p.resolve()),
                st.st_dev,
                st.st_ino,
                st.st_size,
                st.st_mtime_ns,
                st.st_ctime_ns,
            )
            cached = _SHA256_CACHE.get(cache_key)
            if cached is not None:
                return cached
        h = hashlib.sha256()
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
        digest = h.hexdigest()
        if cache_key is not None:
            st_after = os.fstat(fh.fileno())
            if (
                st_after.st_size,
                st_after.st_mtime_ns,
                st_after.st_ctime_ns,
            ) == (st.st_size, st.st_mtime_ns, st.st_ctime_ns):
                coarse_tick = (st.st_ctime_ns % 10_000_000 == 0) and (st.st_mtime_ns % 10_000_000 == 0)
                if not coarse_tick or (time.time_ns() - max(st.st_mtime_ns, st.st_ctime_ns) > 2_000_000_000):
                    if len(_SHA256_CACHE) >= _SHA256_CACHE_MAX_ENTRIES:
                        _SHA256_CACHE.pop(next(iter(_SHA256_CACHE)))
                    _SHA256_CACHE[cache_key] = digest
        return digest


def invalidate(folder: str | Path, name: str = NAME) -> None:
    """Remove the manifest BEFORE the files it covers are changed."""
    (Path(folder) / name).unlink(missing_ok=True)


def begin(folder: str | Path, producer: str, name: str = NAME) -> None:
    """Start a generation: write the producer marker (it stays) and remove the old manifest, before any other
    file of the folder changes. From then on the folder is only usable with a complete seal."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    (folder / MARKER).write_text(f"{producer}\n")
    invalidate(folder, name)


def is_generated(folder: str | Path) -> bool:
    """A folder written by this program (it has a producer marker or a manifest)."""
    folder = Path(folder)
    return (folder / MARKER).exists() or (folder / NAME).exists() or (folder / "provenance.json").exists()


def previous_artifacts(folder: str | Path, name: str = NAME) -> dict:
    """{file: sha256} of the folder's current manifest (read before a producer starts a new generation), so that
    stale outputs of the previous generation can be removed without touching files this program never wrote."""
    try:
        arts = json.loads((Path(folder) / name).read_text()).get("artifacts") or {}
        return {str(k): str(v) for k, v in arts.items()} if isinstance(arts, dict) else {}
    except (OSError, ValueError):
        return {}


_NESTED_DIRS = ("clean_reads", "reports", "contigs", "tables", "imputations", "bootstrap", "realizations", "kreports")

STALE_NAME = re.compile(r"(imputations/(counts|ledger|ancombc2_results|structural_zeros)_\d{3,}\.tsv"
                        r"|imputations/warnings_\d{3,}\.txt|collapsed\.tsv"
                        r"|mi_results\.tsv|mi_structural_zeros\.tsv|unique_counts\.tsv"
                        r"|equivalence_classes\.tsv|contamination_qc\.tsv|hit_evidence\.tsv"
                        r"|tables/marker_cross_check\.tsv"
                        # em-uncertainty realizations, da-robustness per-fit tables, strain-evidence figures
                        r"|(bootstrap|realizations)/counts_\d{3,}\.tsv|fits/[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+\.(tsv|txt)"
                        r"|figures/[A-Za-z0-9_.-]+\.(png|pdf)|(clean_reads|reports)/[A-Za-z0-9_.-]+"
                        r"|kreports/(?:[A-Za-z0-9_.-]+/)?[A-Za-z0-9_.-]+\.(?:kreport|report\.tsv))")


def remove_stale(folder: str | Path, previous: dict, keep, *, allowed_names=None) -> None:
    """Delete outputs the previous generation sealed (imputation tables, collapsed.tsv, unique_counts.tsv,
    equivalence_classes.tsv, contamination_qc.tsv, hit_evidence.tsv, mi_results.tsv, mi_structural_zeros.tsv)
    that this one does not write
    again. A caller may restrict the operation to its own exact flat filenames through allowed_names.
    Only names this program writes, only regular files inside the folder (never through a link), and only
    when the file is still exactly the sealed one (a file replaced since is somebody else's and stays)."""
    folder = Path(folder)
    base = folder.resolve()
    for rel in sorted(set(previous) - set(keep)):
        allowed = STALE_NAME.fullmatch(rel) if allowed_names is None else rel in allowed_names and Path(rel).name == rel
        if not allowed:
            continue
        parts = Path(rel).parts
        f = folder / rel
        if f.is_symlink() or any((folder / Path(*parts[:i])).is_symlink() for i in range(1, len(parts))):
            continue
        if f.is_file() and base in f.resolve().parents and sha256(f) == previous[rel]:
            f.unlink()


def seal(folder: str | Path, files, record: dict | None = None, name: str = NAME) -> dict:
    """Write the manifest last: the record plus the sha256 of every listed file (paths relative to `folder`)."""
    from .io_utils import staged
    folder = Path(folder)
    files = list(files)
    if not files:
        raise ManifestError(f"nothing to seal in {folder}: a manifest must list its artifacts")
    rec = {**(record or {}), "sealed": time.strftime("%Y-%m-%d %H:%M:%S"),
           "artifacts": {str(f): sha256(folder / f) for f in files}}
    with staged(folder / name) as tmp:
        tmp.write_text(json.dumps(rec, indent=2) + "\n")
    return rec


def verify(folder: str | Path, name: str = NAME, required=(), what: str = "files") -> dict:
    """The manifest record when every listed file is present with the recorded checksum and every `required`
    file is listed; ManifestError otherwise."""
    folder = Path(folder)
    mf = folder / name
    if not mf.exists():
        raise ManifestError(f"{mf} not found (no manifest): the {what} in {folder} are not a complete, published generation "
                            "(an interrupted step, or made by an older version); run the step that makes them again")
    try:
        rec = json.loads(mf.read_text())
    except ValueError as e:
        raise ManifestError(f"{mf} is not a readable manifest ({e}); run the step again") from None
    arts = rec.get("artifacts") or {}
    if not arts:
        raise ManifestError(f"{mf} lists no artifacts: not a seal; run the step again")
    missing = [f for f in required if f not in arts]
    if missing:
        raise ManifestError(f"{mf} does not cover {', '.join(missing)}; run the step again")
    changed = sorted(_changed_label(folder, f) for f, h in arts.items()
                     if not (folder / f).exists() or sha256(folder / f) != h)
    if changed:
        raise ManifestError(f"the {what} in {folder} changed after they were sealed by the manifest "
                            f"({', '.join(changed[:5])}); run the step that makes them again")
    return rec


def resolve_artifact(path: str | Path) -> tuple[Path, str]:
    """Resolve `path` to `(sealed_folder, rel_key)` using the nested artifact layout rules."""
    p = Path(path)
    for cand in (p, p.absolute()):
        folder = cand.parent
        rel = cand.name
        if is_generated(folder):
            return folder, rel
        if folder.name in _NESTED_DIRS and is_generated(folder.parent):
            return folder.parent, f"{folder.name}/{cand.name}"
        if folder.parent.name == "kreports" and is_generated(folder.parent.parent):
            return folder.parent.parent, f"kreports/{folder.name}/{cand.name}"
        if cand.name == "control_samples.tsv" and is_generated(folder / "control_reads"):
            return folder / "control_reads", "../control_samples.tsv"
    return p.parent, p.name


def verify_file(path: str | Path, what: str = "files") -> dict:
    """The manifest record of the folder holding `path`, which must list exactly this file (by name) with an
    unchanged checksum: a consumer uses only files covered by a verified seal, never another file next to them."""
    path = Path(path)
    folder, rel = resolve_artifact(path)
    for name in ("provenance.json", NAME):
        if (folder / name).exists():
            rec = verify(folder, name, what=what)
            if rel not in (rec.get("artifacts") or {}):
                raise ManifestError(f"{path} is not covered by the manifest {folder / name}; use the sealed files "
                                    f"({', '.join(sorted(rec['artifacts']))})")
            return rec
    raise ManifestError(f"{folder} has no manifest (provenance.json / {NAME}): {path} is not part of a published "
                        "generation; use the tables written by panel-quant / taxa-table")


def sealed_bytes(folder: str | Path, rel: str, rec: dict, rerun: str = "run the step that makes it again") -> bytes:
    """The bytes of `folder/rel`, read once and checked against the sha256 the manifest record `rec` lists for
    `rel` (a consumer then parses these bytes, never the file a second time)."""
    path = Path(folder) / rel
    want = (rec.get("artifacts") or {}).get(rel)
    if want is None:
        raise ManifestError(f"{path} is not covered by the manifest of {folder}")
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != want:
        raise ManifestError(f"{path} changed after it was sealed; {rerun}")
    return data


def private_copies(files: dict, dest: str | Path) -> dict:
    """Copy each input into `dest` (the consumer's own staging folder) and check every copy against the sha256
    its manifest recorded (None: an input without a manifest), so the consumer reads files that cannot change
    underneath it. Returns {original path (str): copy}."""
    import shutil
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    out = {}
    for i, (f, want) in enumerate(files.items()):
        copy = dest / f"{i}_{Path(f).name}"
        shutil.copyfile(f, copy)
        if want is not None and sha256(copy) != want:
            raise ManifestError(f"{f} changed after its manifest was verified (the copy's checksum differs); run the "
                                "step that makes it again")
        out[str(f)] = copy
    return out


def verify_consumed(paths, what: str = "files") -> None:
    """Inputs that this program wrote are used only as part of their sealed generation: for every input whose
    folder carries a producer marker or a manifest, that folder's manifest must exist, list the file, and match
    the checksum of each consumed file. A folder with a marker but no manifest (a producer that started and did
    not finish) is refused. Each folder is checked once; unconsumed sibling files and files in folders this
    program did not write are not hashed."""
    by_folder: dict[Path, list[str]] = {}
    for p in paths:
        if p is None:
            continue
        folder, rel = resolve_artifact(Path(p).absolute())
        if is_generated(folder):
            by_folder.setdefault(folder, []).append(rel)
    for folder, rel_names in by_folder.items():
        name = "provenance.json" if (folder / "provenance.json").exists() else NAME
        mf = folder / name
        if not mf.exists():
            raise ManifestError(f"{mf} not found (no manifest): the {what} in {folder} are not a complete, published generation "
                                "(an interrupted step, or made by an older version); run the step that makes them again")
        try:
            rec = json.loads(mf.read_text())
        except ValueError as e:
            raise ManifestError(f"{mf} is not a readable manifest ({e}); run the step again") from None
        arts = rec.get("artifacts") if isinstance(rec, dict) else None
        if not isinstance(arts, dict) or not arts:
            raise ManifestError(f"{mf} lists no artifacts: not a seal; run the step again")
        wanted = sorted(set(rel_names))
        missing = [r for r in wanted if r not in arts]
        if missing:
            raise ManifestError(f"{', '.join(missing)} in {folder} not covered by the manifest {mf}: not "
                                "part of the published generation; run the step that makes them again")
        changed = [_changed_label(folder, r) for r in wanted
                   if not (folder / r).exists() or sha256(folder / r) != arts[r]]
        if changed:
            raise ManifestError(f"the {what} in {folder} changed after they were sealed by the manifest "
                                f"({', '.join(changed[:5])}); run the step that makes them again")
