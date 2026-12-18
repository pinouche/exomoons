"""Fingerprint scientific inputs before resuming a search or experiment."""
import hashlib
import json
import os
import sys
from importlib.metadata import version

from . import config


def digest(*values):
    return hashlib.sha256(json.dumps(values, sort_keys=True, default=str).encode()).hexdigest()


def run_identity(*scripts):
    root = config.ROOT
    paths = [root / "uv.lock", *sorted((root / "src/exomoons").glob("*.py")),
             *(root / "scripts" / s for s in scripts), config.MANIFEST,
             config.RESULTS / "planets.csv", config.DEPTH_CALIBRATION,
             config.RESULTS / "calibration.json", config.RESULTS / "v2/calibration_v2.json",
             config.RESULTS / "v2/decisions_v2.json"]
    files = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths if p and p.is_file()}
    env = {k: v for k, v in os.environ.items() if k.startswith("EXOMOONS_") and k not in {
        "EXOMOONS_V2_ORDER", "EXOMOONS_GAUNTLET", "EXOMOONS_RUN"}}
    versions = {k: version(k) for k in ("pandoramoon", "numba", "numpy", "scipy", "batman-package", "wotan")}
    return digest(files, config.RUN, config.GAUNTLET, env, versions, sys.version)


def photometry_identity(paths):
    """Hash file contents in manifest order, including absent entries."""
    values = []
    for path in paths:
        p = config.DATA / path
        checksum = None
        if p.is_file():
            with p.open("rb") as f:
                checksum = hashlib.file_digest(f, "sha256").hexdigest()
        values.append((path, checksum))
    return digest(values)
