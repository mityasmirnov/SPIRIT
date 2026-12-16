"""The README examples, run exactly as written."""
import re
from pathlib import Path

README = (Path(__file__).resolve().parents[2] / "README.md").read_text()


def test_readme_python_example(capsys):
    code = re.search(r"```python\n(.*?)```", README, re.S).group(1)
    expected = re.search(r"Expected output:\n\n```text\n(.*?)```", README, re.S).group(1)
    exec(code, {})
    assert capsys.readouterr().out.split() == expected.split()


def test_readme_quick_start_counts():
    # the numbers the README states for the test profile; tests/default.nf.test checks them on a pipeline run
    assert "76 files; 63 pass, 3 check and 10 fail" in README
