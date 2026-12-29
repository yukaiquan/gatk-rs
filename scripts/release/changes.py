#!/usr/bin/env python3
"""Print what CHANGELOG.md says about a version, for the top of its Release page.

Usage: changes.py v0.1.5
"""
import os, re, sys

CHANGELOG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../CHANGELOG.md")


def changes(version):
    """The section of a version, without its heading."""
    with open(CHANGELOG, encoding="utf-8") as f:
        sections = re.split(r"^## (.*)\n", f.read(), flags=re.M)[1:]
    text = dict(zip(sections[::2], sections[1::2])).get(version.removeprefix("v"), "").strip()
    if not text:
        sys.exit(f"CHANGELOG.md has no section for {version}; add one first")
    return text


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    print(f"# What is new in {sys.argv[1]}\n\n{changes(sys.argv[1])}\n")
