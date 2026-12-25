"""The run lists of the command line: --run 1,2,4-8,11-15,20,21 and --run all."""
from __future__ import annotations

from types import SimpleNamespace

import pytest

from wtracker.cli import build_parser
from wtracker.config import runspec
from wtracker.errors import ConfigError


def _job(runs, catalog):
    return SimpleNamespace(name="j", runs=runs, catalog=SimpleNamespace(runs={r: None for r in catalog}))


def test_parse_the_example():
    assert runspec.parse("1,2,4-8,11-15,20,21") == [1, 2, 4, 5, 6, 7, 8, 11, 12, 13, 14, 15, 20, 21]
    assert runspec.parse(" 53 , 55-56 ") == [53, 55, 56]
    assert runspec.parse("7-7") == [7]
    assert runspec.parse("all") == runspec.parse("ALL") == runspec.ALL


@pytest.mark.parametrize("bad", ["", "1,,2", "5-3", "4-", "-4", "a", "1-2-3", "1;2", "all,3"])
def test_parse_rejects(bad):
    with pytest.raises(ValueError):
        runspec.parse(bad)


def test_parse_all_not_allowed():
    with pytest.raises(ValueError, match="not possible"):
        runspec.parse("all", allow_all=False)


def test_compact():
    assert runspec.compact([1, 2, 4, 5, 6, 7, 8, 11, 12, 13, 14, 15, 20, 21]) == "1,2,4-8,11-15,20,21"
    assert runspec.compact([9, 3, 4, 5]) == "9,3-5"
    assert runspec.compact([]) == ""


def test_select():
    job = _job([3, 1], range(1, 30))
    assert runspec.select(None, job) == [3, 1]                       # no --run: the job's runs
    assert runspec.select([runspec.ALL], job) == [3, 1]              # --run all: the same
    assert runspec.select([[5, 6], [2, 5]], job) == [5, 6, 2]        # repeated --run: order kept, each once
    with pytest.raises(ConfigError, match="goes alone"):
        runspec.select([runspec.ALL, [2]], job)
    with pytest.raises(ConfigError, match=r"runs 30-32 are not in the catalog .*its runs: 1-29"):
        runspec.select([[28, 29, 30, 31, 32]], job)
    with pytest.raises(ConfigError, match="no run list"):
        runspec.select([runspec.ALL], _job([], [1]))


def test_cli_options():
    p = build_parser()
    a = p.parse_args(["reco", "J", "--run", "1,2,4-8", "--run", "20"])
    assert a.run == [[1, 2, 4, 5, 6, 7, 8], [20]]
    assert p.parse_args(["combine", "J", "--run", "all"]).run == [runspec.ALL]
    assert p.parse_args(["runs", "add", "J", "--run", "60-62"]).run == [[60, 61, 62]]
    for argv in (["reco", "J", "--run", "8-4"], ["runs", "add", "J", "--run", "all"]):
        with pytest.raises(SystemExit):
            p.parse_args(argv)
