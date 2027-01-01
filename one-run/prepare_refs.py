"""Use pinned author implementations for optional calibration checks."""
from pathlib import Path
import ast
import shutil
import subprocess
import sys

root, dst = map(lambda arg: Path(arg).resolve(), sys.argv[1:])
versions = {
    "tight-privacy-audit-in-one-run": "4d0a20a22163d8653b4331b1aa310900a8bb1768",
    "PAABT": "a48ecc045a0efbda17bd29368522e55c2139eb43",
    "PrivacyGuard": "170818d3d0f033037f969be0cad2db94e80a354e",
}
dst.mkdir(exist_ok=False)
def source(project, path):
    return subprocess.check_output(["git", "-C", str(root / project),
                                    "show", versions[project] + ":" + path], text=True)

(dst / "onerun").mkdir()
for stem in ("__init__", "profile", "mechanisms", "tail", "validate", "audit"):
    path = "onerun/" + stem + ".py"
    (dst / path).write_text(source("tight-privacy-audit-in-one-run", path))
def extract(code, names):
    functions = {n.name: n for n in ast.walk(ast.parse(code))
                 if isinstance(n, ast.FunctionDef) and n.name in names}
    for name in names:
        n = functions[name]
        yield "\n".join(code.splitlines()[n.lineno-1:n.end_lineno])
paabt = source("PAABT", "PA_as_BT/conversion.py")
(dst / "paabt.py").write_text(
    "from scipy.stats import binom\n" + next(extract(paabt, ["v_sophiscated"])) + "\n")
meta = source("PrivacyGuard", "privacy_guard/analysis/mia/fdp_analysis_node.py")
(dst / "metacheck.py").write_text(
    "\n".join(meta.splitlines()[:10]) + "\n# Isolated methods with constant test parameters.\n" +
    "from typing import Callable, Tuple\nclass Check:\n    threshold=.05\n    k=2\n" +
    "\n".join(extract(meta, ["rh_with_cap","audit_rh_with_cap"])) + "\n")

