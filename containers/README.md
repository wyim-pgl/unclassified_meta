# Build the unclassified-meta image

The [Singularity guide](../wiki/Singularity.md) shows how to run an existing SIF. The recipe builds one Linux x86-64 CPU image. Reference collections, host genomes and classifier indexes stay outside it.

## Requirements

Use Bash, Git, Rust 1.86 or newer with Cargo, and a SingularityCE installation with user builds enabled. Verify that the temporary filesystem supports Linux file permissions and symbolic links. The tested build used SingularityCE 4.4.0 and a private workspace on a 32 GiB Linux tmpfs. Check free space and available memory first. Use a local Linux filesystem with sufficient space if memory is limited.

## Build from a clean public checkout

Run from the repository root. The recipe reads two directories in its working directory. `source` contains a Git export of the application and its examples. `native` contains the three helpers built from the matching Rust sources. Git metadata, user environments and datasets are excluded.

```bash
set -euo pipefail
repo=$PWD
rev=$(git rev-parse HEAD)
work=$(mktemp -d)
mkdir -p "$work/native" "$work/cache" "$work/tmp"
git archive --prefix=source/ "$rev" README.md LICENSE pyproject.toml src config configs environment.yml environment-r.yml benchmarks tests/make_synthetic.py tests/make_synthetic_counts.py | tar -x -C "$work"
printf '%s\n' "$rev" > "$work/source/COMMIT"
git archive "$rev" native | tar -x -C "$work/tmp"
cargo build --release --locked --manifest-path "$work/tmp/native/Cargo.toml" --target-dir "$work/compiled"
cp "$work/compiled/release/"{um-em,um-fragments,um-paf} "$work/native/"
cp "$repo/containers/unclassified-meta.def" "$work/"
export SINGULARITY_CACHEDIR="$work/cache" SINGULARITY_TMPDIR="$work/tmp"
cd "$work"
image="$repo/unclassified-meta-$(git -C "$repo" rev-parse --short=7 "$rev")-linux-x86_64.sif"
singularity build --fakeroot "$image" unclassified-meta.def
cd "$repo"
sha256sum "$(basename "$image")" > "$image.sha256"
singularity run --cleanenv "$image" --version
```

The base image is pinned by digest. The recipe checks the upstream PenguiN archive and MaAsLin 3 source before installation. The environment files constrain major dependencies. Solved builds are recorded inside the image at `/opt/unclassified-meta/unclassified_meta.explicit.txt` and `/opt/unclassified-meta/unclassified_meta_r.explicit.txt`. Rebuilding later can resolve different transitive packages. Use the checksum supplied with your particular SIF.

## Test the image

Keep tests and their temporary files in a writable host directory. The following command exercises the installed package without loading the checkout’s Python sources. The R checks use real packages.

```bash
check=$(mktemp -d)
mkdir "$check/tmp"
git archive "$rev" tests | tar -x -C "$check"
singularity exec --cleanenv --containall --bind "$check:/work,$check/tmp:/tmp" --pwd /work "$image" python -m pytest -q -rs -p no:cacheprovider tests/test_e2e.py tests/test_microbial_panel.py tests/test_native_em.py tests/test_native_fragments.py tests/test_native_paf.py tests/test_da_mixed.py tests/test_maaslin3_contract.py
```

A usable image must also pass the [three-sample walkthrough](../wiki/Singularity.md). Keep the image and checksum together outside Git. After verification, remove only the temporary directories created by this build.
