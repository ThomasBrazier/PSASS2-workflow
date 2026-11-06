"""Static checks on the rule files, which need no Snakemake installation."""

import re
from pathlib import Path

import pytest

REPO = Path(__file__).parent.parent
RULE_START = re.compile(r"^(?:rule|checkpoint) (\w+):$", re.MULTILINE)


def read_rules() -> dict[str, str]:
    """Return the text of each rule in workflow/rules, by rule name."""
    rules = {}
    for path in sorted((REPO / "workflow" / "rules").glob("*.smk")):
        text = path.read_text()
        starts = list(RULE_START.finditer(text))
        ends = [*(start.start() for start in starts[1:]), len(text)]
        for start, end in zip(starts, ends):
            rules[start.group(1)] = text[start.start() : end]
    return rules


RULES = read_rules()


def directive_path(rule_text: str, directive: str) -> str | None:
    """Return the path given to a directive of a rule, or None without one."""
    match = re.search(
        rf'^    {directive}:\n        "([^"]+)",$', rule_text, re.MULTILINE
    )
    return match.group(1) if match else None


def test_rules_are_found():
    assert "merge_lanes" in RULES
    assert "freebayes_chunks" in RULES


@pytest.mark.parametrize("rule", RULES)
def test_rule_has_a_description(rule):
    assert re.match(r'\S.*:\n    """\S', RULES[rule])


@pytest.mark.parametrize("rule", RULES)
def test_rule_has_a_log(rule):
    assert directive_path(RULES[rule], "log") is not None


@pytest.mark.parametrize("rule", RULES)
def test_rule_benchmark_mirrors_its_log(rule):
    log = directive_path(RULES[rule], "log")
    expected = log.replace("logs/", "benchmarks/", 1).removesuffix(".log") + ".tsv"
    assert directive_path(RULES[rule], "benchmark") == expected


def test_slurm_resources_name_existing_rules():
    profile = (REPO / "profiles" / "slurm" / "config.yaml").read_text()
    section = profile.split("set-resources:\n", 1)[1]
    names = re.findall(r"^  (\w+):$", section, re.MULTILINE)
    assert names
    assert set(names) <= set(RULES)
