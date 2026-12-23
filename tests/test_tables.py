"""The paper's generated tables and quoted numbers must be reproducible from the stored results:
regenerating them must give byte-identical files to the copies in replication/tables/, which
are the files the manuscript includes."""
import pathlib
import subprocess
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
STORED = ROOT / "benchmark" / "results_paper"


@pytest.mark.skipif(not STORED.exists(), reason="stored results are in the repository archive, "
                    "not in the source distribution")
def test_generated_tables_match_the_committed_copies(tmp_path):
    r = subprocess.run([sys.executable, str(ROOT / "replication" / "make_tables.py"), str(tmp_path)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]
    ref = ROOT / "replication" / "tables"
    names = sorted(p.name for p in ref.iterdir())
    assert names == sorted(p.name for p in tmp_path.iterdir())
    for name in names:
        new = (tmp_path / name).read_bytes()
        assert b"\r\n" not in new, f"{name} written with CRLF line endings"
        # a checkout may convert the committed copies to CRLF (git autocrlf)
        assert new == (ref / name).read_bytes().replace(b"\r\n", b"\n"), name


@pytest.mark.skipif(not STORED.exists(), reason="stored results are in the repository archive, "
                    "not in the source distribution")
def test_figure3_plots_the_recorded_observations(tmp_path):
    pytest.importorskip("matplotlib")
    sys.path.insert(0, str(ROOT / "benchmark"))
    from plot_paper_figure import draw
    draw(STORED, tmp_path / "figure3_speed.pdf")
    new = (tmp_path / "figure3_points.csv").read_bytes()
    ref = (ROOT / "replication" / "figure3_points.csv").read_bytes().replace(b"\r\n", b"\n")
    assert new == ref

@pytest.mark.parametrize("missing", ["common/1_cal_ms.diff", "large/2_two_ms.diff", "large/3_nn_fm.json"])
def test_incomplete_direct_records_fail(tmp_path, missing):
    import shutil
    direct = ROOT / "benchmark" / "head_to_head"
    records = tmp_path / "recorded"
    shutil.copytree(direct / "recorded", records)
    (records / missing).unlink()
    result = subprocess.run([sys.executable, str(direct / "summarize.py"), str(records)],
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode != 0
    assert pathlib.Path(missing).name in result.stderr
