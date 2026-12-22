"""One image tag everywhere (audit 2026-12-22, item 42): modules, config default, schema default, Dockerfile header, README and the conda pins agree."""
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def _tags(text):
    return set(re.findall(r"ghcr\.io/mityasmirnov/spiritqc:([A-Za-z0-9._-]+)", text))


def test_one_image_tag_everywhere():
    found = {}
    for f in list((ROOT / "modules/local/spiritqc").glob("*/main.nf")) + [ROOT / "nextflow.config", ROOT / "docker/Dockerfile", ROOT / "README.md"]:
        found[f.relative_to(ROOT).as_posix()] = _tags(f.read_text())
    schema = json.loads((ROOT / "nextflow_schema.json").read_text())
    default = next(v["properties"]["spiritqc_image"]["default"] for v in schema["$defs"].values() if "spiritqc_image" in v.get("properties", {}))
    found["nextflow_schema.json"] = _tags(default)
    tags = set().union(*found.values())
    assert len(tags) == 1, found


def test_conda_pins_follow_the_image_tag():
    tag = next(iter(_tags((ROOT / "nextflow.config").read_text())))
    for e in (ROOT / "modules/local/spiritqc").glob("*/environment.yml"):
        assert f"SPIRIT@v{tag}" in e.read_text(), e


def test_docker_installs_with_the_constraints_file():
    d = (ROOT / "docker/Dockerfile").read_text()
    assert "-c /constraints.txt" in d and (ROOT / "docker/constraints.txt").exists()
