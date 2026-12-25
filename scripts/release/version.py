#!/usr/bin/env python3
"""Set VERSION for the later steps of the release workflow.

For a tag, VERSION is the tag, which must be "v" and Cargo.toml's version, so
that `gatkrs --version` agrees with the download's name. Other runs get
"v<version>-<commit>".
"""
import os, re, sys

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../Cargo.toml"), encoding="utf-8") as f:
    version = "v" + re.search(r'^version = "(.*)"$', f.read(), re.M).group(1)
if os.environ["GITHUB_REF"].startswith("refs/tags/"):
    tag = os.environ["GITHUB_REF_NAME"]
    if tag != version:
        sys.exit(f"tag {tag} does not match {version}, the version in Cargo.toml")
else:
    version += "-" + os.environ["GITHUB_SHA"][:7]
print(version)
with open(os.environ["GITHUB_ENV"], "a", encoding="utf-8") as f:
    f.write(f"VERSION={version}\n")
