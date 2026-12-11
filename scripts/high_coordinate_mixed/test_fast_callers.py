"""Focused control tests; execute helpers from the real driver without running its CLI."""
import ast
import hashlib
from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest

DRIVER = Path(__file__).with_name("check_remote_reference_joint.py")

class FastCallerControls(unittest.TestCase):
    def test_paths_and_mutation_detection(self):
        tree = ast.parse(DRIVER.read_text())
        helpers = ast.Module(body=[node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in ("caller_path", "verify_callers")], type_ignores=[])
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory)
            state = {"a": SimpleNamespace(fast_callers=False), "out": out, "first": "first", "Path": Path,
                     "r": {"caller_cache": {}}, "save": lambda: None,
                     "sha": lambda path: hashlib.sha256(path.read_bytes()).hexdigest()}
            exec(compile(helpers, str(DRIVER), "exec"), state)
            self.assertEqual(state["caller_path"]("second", "sample", "Rust"), out / "second.sample.Rust.g.vcf")
            state["a"].fast_callers = True
            path = state["caller_path"]("second", "sample", "Rust")
            self.assertEqual(path, out / "first.sample.Rust.g.vcf")
            self.assertNotEqual(path, state["caller_path"]("second", "sample", "Broad"))
            path.write_text("original synthetic text")
            state["r"]["caller_cache"][str(path)] = {"sha256": state["sha"](path)}
            state["verify_callers"]()
            self.assertTrue(state["r"]["caller_cache_verified"])
            path.write_text("changed synthetic text")
            with self.assertRaisesRegex(AssertionError, "Caller changed"):
                state["verify_callers"]()
            path.unlink()
            with self.assertRaises(FileNotFoundError):
                state["verify_callers"]()

if __name__ == "__main__":
    unittest.main()
