#!/usr/bin/env python3
"""Collect CNVPipe release version, pinned Conda environments, and trained model provenance."""

import glob
import json
import os
import platform
import re
import sys


REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def get_cnvpipe_version(repo_root=REPO_ROOT):
    """Read semantic version string from the repository VERSION file."""
    vpath = os.path.join(repo_root, "VERSION")
    if os.path.isfile(vpath):
        with open(vpath, "r") as f:
            val = f.read().strip()
            if val:
                return val
    return "1.0.0"


def parse_conda_envs(repo_root=REPO_ROOT):
    """Parse pinned package versions from envs/*.yaml without requiring PyYAML."""
    envs_dir = os.path.join(repo_root, "envs")
    env_specs = {}
    tool_versions = {}
    if not os.path.isdir(envs_dir):
        return env_specs, tool_versions

    for yml_path in sorted(glob.glob(os.path.join(envs_dir, "*.yaml"))):
        env_name = os.path.basename(yml_path)
        pkgs = []
        in_deps = False
        with open(yml_path, "r") as f:
            for raw in f:
                line = raw.split("#", 1)[0].strip()
                if not line:
                    continue
                if line.startswith("dependencies:"):
                    in_deps = True
                    continue
                if not in_deps:
                    continue
                if line.startswith("- "):
                    item = line[2:].strip()
                    if item in ("pip", "pip:"):
                        continue
                    pkgs.append(item)
                    m = re.match(r"^([A-Za-z0-9_.\-]+)\s*(==|=|>=|<=|<|>)?\s*(.*)$", item)
                    if m:
                        pkg_name = m.group(1)
                        pkg_ver = m.group(3).strip()
                        if pkg_ver and pkg_name not in ("python", "pip"):
                            tool_versions[pkg_name] = pkg_ver
        env_specs[env_name] = pkgs
    return env_specs, tool_versions


def load_canonical_model(repo_root=REPO_ROOT):
    """Load canonical trained model metadata from resources/MODEL_MANIFEST.json."""
    mpath = os.path.join(repo_root, "resources", "MODEL_MANIFEST.json")
    if not os.path.isfile(mpath):
        return {}
    try:
        with open(mpath, "r") as f:
            data = json.load(f)
        cm = data.get("canonical_model", {})
        return {
            "model_id": cm.get("model_id", ""),
            "model_path": cm.get("model_path", ""),
            "model_sha256": cm.get("model_sha256", ""),
            "scaler_path": cm.get("scaler_path", ""),
            "scaler_sha256": cm.get("scaler_sha256", ""),
            "estimator": cm.get("estimator", ""),
            "sklearn_version": cm.get("serialization", {}).get("version", ""),
            "conda_env": cm.get("serialization", {}).get("conda_env", ""),
            "n_features": cm.get("n_features", 0),
        }
    except Exception:
        return {}


def collect_provenance(repo_root=REPO_ROOT):
    """Build full reproducibility provenance dictionary."""
    env_specs, tool_versions = parse_conda_envs(repo_root)
    return {
        "cnvpipe_version": get_cnvpipe_version(repo_root),
        "runtime": {
            "python": sys.version.split()[0],
            "os": f"{platform.system()} {platform.release()} ({platform.machine()})",
        },
        "canonical_model": load_canonical_model(repo_root),
        "tool_versions": tool_versions,
        "conda_environments": env_specs,
    }


def write_provenance_json(out_path, repo_root=REPO_ROOT):
    prov = collect_provenance(repo_root)
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(prov, f, indent=2)
    return prov
