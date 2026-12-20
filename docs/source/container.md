# Container Workflow

ShapePipe ships as a single container image. This page covers what's in it
and the three configuration files (`pyproject.toml`, `uv.lock`, `Dockerfile`)
that determine that. For running the image on a batch cluster (candide,
CANFAR), see [Running on a cluster](clusters.md).

## One image

Every published branch tag (`:develop`, a feature branch, …) uses the same build:
everyday CLI tools (`vim`, `tmux`, `htop`, `rg`, `fd`, `jq`, `bat`, `less`,
`git-lfs`, …) and **all** Python extras (test, lint, doc, jupyter, fitsio,
release) on top of core deps. CI runs the test suite inside it before
publishing, so the image a canfar batch job pulls, a downstream `FROM`
clause builds on, and CI tested are the same bytes.

```bash
apptainer build --sandbox shapepipe docker://ghcr.io/cosmostat/shapepipe:develop
docker run --rm ghcr.io/cosmostat/shapepipe:develop shapepipe_run -c /app/example/config.ini
```

## Two ways to use the image

Apptainer gives you two filesystem postures. Pick based on what you're
doing — and the image is designed to behave correctly in both.

### Read-only SIF — running, testing, batch

```bash
apptainer pull shapepipe.sif docker://ghcr.io/cosmostat/shapepipe:develop
apptainer shell shapepipe.sif

# inside the container — every path under / is read-only except /tmp,
# $HOME, and a few system mounts. This is the right posture for *running*
# things: pipelines, tests, scripts.
cd /app && uv run pytest         # works — see "How read-only mode works"
shapepipe_run -c /app/example/config.ini
```

The image bakes three env vars (`UV_NO_SYNC=1`, `UV_CACHE_DIR=/tmp/uv-cache`,
`COVERAGE_FILE=/tmp/.coverage`) so `uv run`, the uv cache, and pytest-cov
all redirect their writes to `/tmp` (which is tmpfs, always writable).
You shouldn't need to set anything yourself.

What you cannot do in this mode: install new packages, edit `/app`, run
`uv sync`. For any of that, switch to a writable sandbox.

### Writable sandbox — development, exploration

```bash
# Build once. The sandbox is a directory tree, not a SIF.
apptainer build --sandbox sp-dev docker://ghcr.io/cosmostat/shapepipe:develop

# Bind-mount your host clone of the repo so edits-on-host are visible
# inside; install editable against the mount so it shadows /app.
apptainer shell --writable --bind /path/to/local/shapepipe:/mnt/shapepipe sp-dev
pip install -e /mnt/shapepipe

# Ad-hoc additions during exploration:
uv add some-package        # mutates pyproject.toml + uv.lock inside container
uv pip install foo         # throwaway install, doesn't touch pyproject

# When you decide an addition should stick, copy the mutated pyproject /
# uv.lock back to the host repo, commit, and rebuild the image.
```

The image's `/app` filesystem is `chmod -R go+rwX` so non-root users
in a writable sandbox can mutate the venv freely. The default
`UV_NO_SYNC=1` still prevents `uv run` from auto-syncing, which keeps
the venv stable until you explicitly call `uv sync` or `uv add`. Run
`unset UV_NO_SYNC` if you want auto-sync on `uv run` instead.

### How read-only mode works

A SIF is a single immutable file; apptainer mounts it read-only. A
non-`--writable` `apptainer shell` of a sandbox behaves the same way.
Three failure modes appear without the env-var defaults the image bakes
in, all because something tries to write under `/app` or `$HOME`:

| Symptom | Cause | Fix (already baked in) |
|---|---|---|
| `failed to remove .../INSTALLER: Read-only file system` from `uv sync` | uv tries to mutate `/app/.venv` | `UV_NO_SYNC=1` (use `pytest` directly, or `uv run` skips sync) |
| `Failed to initialize cache at $HOME/.cache/uv` | uv cache wants to write under host home | `UV_CACHE_DIR=/tmp/uv-cache` |
| `OSError: Read-only file system: '/app/.coverage'` | pytest-cov erases `/app/.coverage` at startup | `COVERAGE_FILE=/tmp/.coverage` |

If you bypass `/tmp` (e.g. with a custom apptainer profile) you may need
to override these manually.

## Three configuration layers

Three files determine what the image contains. Each has a clear role; the
trick is knowing which one to edit when something changes.

### `pyproject.toml` — what shapepipe needs

Abstract requirements: package metadata, the runtime dependencies of
shapepipe itself, and optional extras (`test`, `jupyter`, `doc`, …). Uses
*minimum* version constraints, not exact pins:

```toml
dependencies = [
    "astropy>=7.0",
    "numpy>=2.0",
    "galsim>=2.8",
    ...
]
```

This is the **single source of truth** for *what kinds of environments
shapepipe is compatible with*. Edit when:

- adding a new dependency (`uv add foo` will edit it for you)
- bumping a minimum when code requires a newer API
- adding/restructuring extras
- changing project metadata (scripts, version, etc.)

### `uv.lock` — which exact versions

Concrete materialization: of all the version combinations that satisfy
`pyproject.toml`, here is the one we've chosen, with hashes for every
package and every transitive dependency. Generated by uv; never
hand-edited.

```bash
uv lock                              # regenerate from pyproject
uv lock --upgrade                    # bump every pin to latest compatible
uv lock --upgrade-package astropy    # bump only one package
uv add 'foo>=1.2'                    # adds to pyproject AND uv.lock
```

Commit `uv.lock` to the repo — that's how reproducibility transfers
between machines. The Dockerfile uses `uv sync --frozen` to install from the
lockfile without resolving dependencies or checking whether it is current.
Regenerate the lock whenever requirements change.

### `Dockerfile` — the build recipe

System-level dependencies (apt packages, binaries, non-Python tools),
multi-stage layout, and the invocations that turn pyproject + lockfile
into a working venv. Edit when:

- adding a system package (apt) or non-Python tool (`vim`, `htop`, …)
- changing the build process (new target, new stage)
- adjusting which extras get pre-installed in which target

The Dockerfile does **not** duplicate Python deps — those come from
`pyproject.toml` via `uv sync --frozen`.

## Common workflows

| Change | What to edit | Then |
|---|---|---|
| Add a Python dep | `uv add foo` | Commit `pyproject.toml` + `uv.lock`; rebuild image |
| Bump a Python pin | `uv lock --upgrade-package foo` | Commit `uv.lock`; rebuild |
| Refresh all pins | `uv lock --upgrade` | Commit `uv.lock` (and any pyproject minimums you bumped); rebuild |
| Add a system tool | Edit Dockerfile apt block | Rebuild — pyproject/lockfile untouched |
| Promote a sandbox install | `uv add foo` *inside* sandbox; copy `pyproject.toml` + `uv.lock` back to host | Commit; rebuild |

The asymmetry is deliberate: Python deps go through pyproject + lockfile
(reproducible, auditable), system deps go through Dockerfile (Debian's
versioning). Don't `apt install` something that has a Python wheel; don't
`pip install` something Debian packages directly (e.g. `source-extractor`).

## Build choices

The image uses plain Python and uv for Python dependencies, and Debian's
`psfex` and `source-extractor` packages for the Astromatic binaries.
See `Dockerfile` for the source-built OpenMPI version and host-compatibility
requirements.

## Shadowing a pure-Python checkout with `PYTHONPATH`

When you need the container to run a different build of a pure-Python library
than the one baked into `/app/.venv` — a feature worktree, an unreleased branch,
or this repository's own `src/` against an older image — prepend the host
checkout to `PYTHONPATH`. Python resolves prepended paths first, so the on-disk
checkout shadows `/app/.venv` without rebuilding the image:

```bash
apptainer exec --bind <data-mounts> <image.sif> bash -c \
  "cd <repo-worktree> && \
   PYTHONPATH=/path/to/libfoo-checkout:<repo-worktree>/src \
   python -m pytest <targets> -o addopts='' -q"
```

- Pass the **parent** of the importable package directory (the directory
  containing `foo/`, not `foo/` itself); separate multiple paths with `:`.
- `-o addopts=''` clears `pyproject.toml`'s pytest defaults when an option's
  plugin (such as `pytest-cov`) is not needed for a quick run.
- Use `PYTHONPATH` shadowing for local verification; land the real change in
  `pyproject.toml` and `uv.lock` so CI and the published image stay in sync.

## Testing container changes: build remotely, pull locally

Avoid running `apptainer build` on a quota-limited cluster — builds are slow
and scratch usage is large. For changes to `Dockerfile`, `pyproject.toml`, or
`uv.lock`:

1. Edit and push your branch.
2. Let `.github/workflows/deploy-image.yml` build, test, and publish
   `ghcr.io/cosmostat/shapepipe:<branch>` (watch with `gh run watch` or
   `gh run list --branch <branch>`).
3. Pull and test on the cluster:
   ```bash
   apptainer pull docker://ghcr.io/cosmostat/shapepipe:<branch>
   ```

On a quota-limited cluster, keep SIFs and Apptainer scratch off `$HOME` by
setting `APPTAINER_TMPDIR` and `APPTAINER_CACHEDIR` to a roomy data partition.
