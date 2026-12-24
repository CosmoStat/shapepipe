#!/usr/bin/env python3
"""The image that every step of the workflow runs in.

    sp container pull           fetch it; on a node with internet
    sp container path           print where it is
    sp container exec CMD...    run a command in it, with this checkout's code

The image holds what the code depends on, and the code itself runs from the checkout. CI
builds one for each state of the Dockerfile and uv.lock and publishes it under their
checksum, so a checkout names its image and a commit keeps it. `sp stream` and `sp stage`
pull it when it is not in ~/.cache/shapepipe, which all nodes see.

A run config's `container:` names another, a file or an unpacked directory. To try a
package the image lacks, unpack it (`apptainer build --sandbox DIR $(sp container path)`),
install into DIR with `apptainer exec --writable DIR pip install ...`, and name DIR there.
"""

import argparse
import hashlib
import os
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

import run_config

REPO = Path(__file__).resolve().parents[2]
IMAGES = "docker://ghcr.io/cosmostat/shapepipe"
CACHE = Path.home() / ".cache" / "shapepipe"


def tag(repo=REPO):
    """The tag of the checkout's image, which .github/workflows/deploy-image.yml computes
    in the same way."""
    content = (repo / "Dockerfile").read_bytes() + (repo / "uv.lock").read_bytes()
    return f"env-{hashlib.sha256(content).hexdigest()[:12]}"


def image(cfg):
    """The image of a run: the one its config names, or the checkout's in the cache."""
    path = Path(cfg.get("container") or CACHE / f"shapepipe-{tag()}.sif")
    if not path.exists():
        sys.exit(f"sp: the image {path} does not exist" + (
            "" if cfg.get("container") else
            "; `sp container pull`, on a node with internet, fetches it"))
    return str(path)


def pull():
    """Fetch the checkout's image into the cache, unless it is there."""
    path = CACHE / f"shapepipe-{tag()}.sif"
    if path.exists():
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(f".part.{path.name}.{os.getpid()}")
    print(f"[image] {IMAGES}:{tag()} -> {path}", flush=True)
    # Layers are unpacked in memory: thousands of small files, slow on a shared disk. A
    # login node limits a user's threads.
    with tempfile.TemporaryDirectory(dir="/dev/shm") as tmp:
        done = subprocess.run(
            ["apptainer", "build", "--disable-cache", "--mksquashfs-args", "-processors 2",
             str(part), f"{IMAGES}:{tag()}"],
            env={**os.environ, "APPTAINER_TMPDIR": tmp}).returncode == 0
    if done:
        part.rename(path)
    part.unlink(missing_ok=True)
    if not done:
        sys.exit("sp: the image did not come. CI publishes it when the tests of the first "
                 "commit with this Dockerfile and uv.lock have passed.")


def apptainer_args(cfg, src=REPO / "src"):
    """What every ``apptainer exec`` of a run takes: the machine's disks and home, the
    source tree the code is imported from, and the run config's ``pythonpath`` and
    ``apptainer_args``."""
    path = ":".join(p for p in (str(src), cfg.get("pythonpath")) if p)
    return ["--cleanenv", "--env", "OMP_NUM_THREADS=1", "--env", "MALLOC_ARENA_MAX=2",
            "--env", f"PYTHONPATH={path}", "--home", str(Path.home()),
            *(["--bind", cfg["binds"]] if cfg.get("binds") else []),
            *shlex.split(cfg.get("apptainer_args") or "")]


def image_revision(path):
    """The commit an image was built from, or None."""
    labels = subprocess.run(["apptainer", "inspect", "--labels", path],
                            capture_output=True, text=True).stdout
    return next((line.split(":", 1)[1].strip() for line in labels.splitlines()
                 if line.startswith("org.opencontainers.image.revision:")), None)


def main():
    p = argparse.ArgumentParser(prog="sp container", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("verb", choices=["pull", "path", "exec"])
    p.add_argument("command", nargs=argparse.REMAINDER)
    a = p.parse_args()
    if a.verb == "pull":
        return pull()
    cfg = run_config.load(REPO / "workflow" / "config.yaml", os.environ.get("SP_RUN_CONFIG"))
    if a.verb == "path":
        return print(image(cfg))
    return subprocess.run(["apptainer", "exec", *apptainer_args(cfg), image(cfg),
                           *a.command]).returncode


if __name__ == "__main__":
    sys.exit(main())
