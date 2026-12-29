#!/usr/bin/env python3
"""Set VERSION for the later steps of the release workflow.

A release is "v" and Cargo.toml's version, so that `gatkrs --version` agrees
with the download's name: a pushed tag must be exactly that, and a run with
PUBLISH=true must be on main, with no such tag yet. Either needs a section in
CHANGELOG.md. Other runs get "v<version>-<commit>".
"""
import os, re, subprocess, sys

from changes import changes

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../Cargo.toml"), encoding="utf-8") as f:
    version = "v" + re.search(r'^version = "(.*)"$', f.read(), re.M).group(1)
ref = os.environ["GITHUB_REF"]
if ref.startswith("refs/tags/"):
    if ref != f"refs/tags/{version}":
        sys.exit(f"{ref} does not match {version}, the version in Cargo.toml")
    changes(version)
elif os.environ.get("PUBLISH") == "true":
    if ref != "refs/heads/main":
        sys.exit(f"releases are published from main, not {ref}")
    if subprocess.check_output(["git", "ls-remote", "--tags", "origin", f"refs/tags/{version}"]):
        sys.exit(f"{version} is already tagged; raise the version in Cargo.toml first")
    changes(version)
else:
    version += "-" + os.environ["GITHUB_SHA"][:7]
print(version)
with open(os.environ["GITHUB_ENV"], "a", encoding="utf-8") as f:
    f.write(f"VERSION={version}\n")
