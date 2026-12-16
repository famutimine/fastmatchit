"""Executes every ```python block in docs/USAGE.md, in order, in one namespace."""
import pathlib
import re
import warnings

import matplotlib

matplotlib.use("Agg")


def test_usage_examples_run(tmp_path, monkeypatch):
    warnings.simplefilter("ignore")
    monkeypatch.chdir(tmp_path)
    text = (pathlib.Path(__file__).parents[1] / "docs" / "USAGE.md").read_text()
    blocks = re.findall(r"```python\n(.*?)```", text, flags=re.S)
    assert len(blocks) > 20
    ns = {}
    for i, code in enumerate(blocks):
        try:
            exec(compile(code, f"USAGE.md block {i + 1}", "exec"), ns)
        except Exception as e:
            raise AssertionError(f"USAGE.md block {i + 1} failed: {e!r}\n{code}") from e
        import matplotlib.pyplot as plt
        plt.close("all")
