"""Make pysmatch 2.3.0 importable on Windows (and other case-insensitive file systems).

Its wheel contains both pysmatch/Matcher.py (the Matcher class) and pysmatch/matcher.py (a
two-line shim that imports from .Matcher). On a case-insensitive file system these are the same
file, the shim overwrites the class, and `import pysmatch` fails with
"No module named 'pysmatch.Matcher'". This script writes the class file back from the wheel.
It changes nothing else. Run it with the Python of the environment where pysmatch is installed.
"""
import pathlib
import subprocess
import sys
import tempfile
import zipfile

import importlib.util

spec = importlib.util.find_spec("pysmatch")
if spec is None or not spec.submodule_search_locations:
    sys.exit("pysmatch is not installed in this environment")
pkg = pathlib.Path(list(spec.submodule_search_locations)[0])
with tempfile.TemporaryDirectory() as td:
    subprocess.run([sys.executable, "-m", "pip", "download", "--no-deps", "--disable-pip-version-check",
                    "-q", "-d", td, "pysmatch==2.3.0"], check=True)
    whl = next(pathlib.Path(td).glob("pysmatch-2.3.0-*.whl"))
    with zipfile.ZipFile(whl) as z:
        code = z.read("pysmatch/Matcher.py")
# the file must be named exactly Matcher.py: Python checks the case of module file names
for p in list(pkg.iterdir()):
    if p.name.lower() == "matcher.py":
        p.unlink()
target = pkg / "Matcher.py"
target.write_bytes(code)
print("restored the Matcher class in", target)
