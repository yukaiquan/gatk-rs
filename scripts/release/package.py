#!/usr/bin/env python3
"""Pack a built gatkrs for download.

    package.py --program target/.../gatkrs --target RUST-TARGET --name gatkrs-v0.1.0-linux-x86_64

writes dist/NAME.tar.gz (dist/NAME.zip for Windows) holding one directory NAME:
the program, README.md (docs/DOWNLOADS.md), LICENSE, NOTICE, the notices kept in
docs/ and THIRD-PARTY-LICENSES.txt, the licenses of every crate linked in.
Requires only the Python standard library and cargo.
"""
import argparse, json, os, shutil, subprocess

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../.."))
MIT = """Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
"""


def linked_crates(target):
    """The crates reachable through normal dependencies on this target."""
    meta = json.loads(subprocess.check_output(
        ["cargo", "metadata", "--format-version", "1", "--locked", "--filter-platform", target], cwd=ROOT))
    nodes = {n["id"]: n for n in meta["resolve"]["nodes"]}
    seen, todo = set(), [meta["resolve"]["root"]]
    while todo:
        i = todo.pop()
        if i not in seen:
            seen.add(i)
            todo += [d["pkg"] for d in nodes[i]["deps"] if any(k["kind"] is None for k in d["dep_kinds"])]
    seen.discard(meta["resolve"]["root"])
    return sorted((p for p in meta["packages"] if p["id"] in seen), key=lambda p: (p["name"], p["version"]))


def licenses(target):
    out = ["gatkrs is built with the Rust standard library (MIT OR Apache-2.0,",
           "https://github.com/rust-lang/rust, copyright The Rust Project Contributors)",
           "and the crates below."]
    for p in linked_crates(target):
        where = os.path.dirname(p["manifest_path"])
        out += ["", "=" * 78, f"{p['name']} {p['version']}: {p['license']}", p["repository"] or "", ""]
        files = sorted(f for f in os.listdir(where)
                       if f.upper().startswith(("LICEN", "COPYING", "COPYRIGHT", "NOTICE", "UNLICENSE"))
                       and os.path.isfile(os.path.join(where, f)))
        for f in files:
            with open(os.path.join(where, f), encoding="utf-8", errors="replace") as h:
                out += [f"--- {f} ---", h.read().rstrip(), ""]
        if not files:
            if p["license"] != "MIT":
                raise SystemExit(f"{p['name']}: no license file, and no text kept here for {p['license']}")
            out += ["Copyright (c) " + (", ".join(p["authors"]) or f"the {p['name']} authors"), "", MIT]
    return "\n".join(out) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--program", required=True)
    ap.add_argument("--target", required=True)
    ap.add_argument("--name", required=True)
    a = ap.parse_args()
    dist = os.path.join(ROOT, "dist")
    top = os.path.join(dist, a.name)
    os.makedirs(top)
    shutil.copy(a.program, top)
    shutil.copy(os.path.join(ROOT, "docs/DOWNLOADS.md"), os.path.join(top, "README.md"))
    for f in ("LICENSE", "NOTICE"):
        shutil.copy(os.path.join(ROOT, f), top)
    shutil.copytree(os.path.join(ROOT, "docs/third-party-notices"), os.path.join(top, "third-party-notices"))
    with open(os.path.join(top, "THIRD-PARTY-LICENSES.txt"), "w", encoding="utf-8", newline="\n") as f:
        f.write(licenses(a.target))
    print(shutil.make_archive(top, "zip" if "windows" in a.target else "gztar", dist, a.name))


if __name__ == "__main__":
    main()
