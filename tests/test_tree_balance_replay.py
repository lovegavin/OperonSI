"""Replay rooted tree statistics per docs/protocol/operator.md and docs/protocol/form-info.md."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

from operonsi.capsules import interpreter, validation
from operonsi.libraries.package import file_sha256
from runtime_assets import install
from scripts import build_tree_balance_library as lib
from scripts import independent_library as releases, library_maintenance
from scripts.verify_operator_assets import operators
from test_newick_replay import _environment, _run, digest
from test_tabular_roundtrip import readback
import test_tree_balance as balance


def replay(tmp_path, wheel):
    bio = pytest.importorskip("Bio")
    dendropy = pytest.importorskip("dendropy")
    data = tmp_path / "data"
    data.mkdir()
    asset = install(data)
    (meta, files), = operators(wheel)
    name = balance.NAME
    key = meta["library_id"], meta["library_version"], meta["operator_id"]
    assert key == ("operonsi-tree-balance", "1.0.0", "tree_balance.tree_balance")
    assert meta == lib.metadata(name) and files["operator.py"] == lib.source(name)
    pair = meta, files["operator.py"].decode()
    validation.check_files(key, pair, files)
    env, binary, version = _environment(tmp_path, data, pair)
    cases = json.loads(files["validation.json"])["cases"]
    assert len(cases) == 202
    fixtures = list(balance.examples(name))
    ape = {}
    exe = os.getenv("OPERONSI_TREE_R")
    if exe:
        raw = subprocess.check_output([exe, "--slave", "--vanilla", "-f", str(balance.ORIGINALS)])
        fixtures.extend(balance.originals(name, raw))
        ape = balance.direct(exe, fixtures)
    else:
        sources = {r["input"]["key"]: r["input"]["original"] for r in cases[::2]}
        for dataset in ("eurodist", "USArrests", "mtcars", "swiss", "states"):
            src = sources[dataset]
            assert src["source"] == "R datasets" and src["data"] == dataset
            extra = {k: src[k] for k in ("source", "data", "linkage", "original_names")}
            fixtures.append(balance.material(len(fixtures), dataset, src["newick"], **extra))
    samples = {k: (f, p, s) for k, f, p, s in fixtures}
    assert len(samples) == len(fixtures) == 101
    drivers = {path.name: file_sha256(path) for path in (balance.ORIGINALS, balance.REFERENCE, Path(balance.__file__))}
    for first, second in zip(cases[::2], cases[1::2], strict=True):
        assert first["input"]["key"] == second["input"]["key"]
        assert first["reference"]["version"] == "ape 5.8.1, R 4.3.3"
        assert second["reference"]["version"] == "DendroPy " + dendropy.__version__
        assert first["input"]["reference_systems"] == ["linux"]
        assert second["input"]["reference_systems"] == ["linux", "win32"]
    assert {row["input"]["key"] for row in cases[::2]} == samples.keys()

    def compare(row):
        req = row["input"]
        label = req["key"]
        args, opts, source = samples[label]
        assert args["tree"] == req["tree"] and opts == row["parameters"] and source == req["original"]
        assert req["drivers"] == drivers and req["runtime"] == "CPython 3.12.16"
        actual, call = _run(env, pair, args, opts)
        assert validation.canonical(actual) == validation.canonical(req["observed_outputs"])
        tips, direct = balance.independent(name, args, opts)
        assert tips == req["alignment"] == source["tips"]
        balance.check(name, actual, opts, tips, direct)
        is_ape = row["input"]["reference_systems"] == ["linux"]
        expected = ape.get(label, row["expected"]) if is_ape else direct
        observed = [int(v) if type(v) is bool else v for v in balance.numbers(actual)]
        deviation = balance.check(name, actual, opts, tips, expected)
        assert deviation <= row["tolerance"] == balance.LIMITS[name]
        assert row["metric"] == "max_abs" and row["conclusion"] == "pass"
        new = dict(row, observed=observed, expected=expected, deviation=deviation)
        delta = {k: validation._difference(new[k], row[k]) for k in ("observed", "expected")}
        assert new == row
        return call, dict(measurement=new, difference_from_record=delta, direct_reference=not is_ape or bool(ape))

    def reject(row):
        label, args, opts = row
        pin = digest([args, opts])
        with pytest.raises(ValueError) as exc:
            interpreter._run(env, pair, args, opts)
        reason = str(exc.value)
        assert reason and all(k not in reason for k in ("Traceback", "timeout", "operator exited"))
        assert pin == digest([args, opts])
        return label, dict(input_sha256=pin, reason=reason)

    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(compare, cases))
        rejected = dict(pool.map(reject, balance.negatives(name)))
    assert len(rejected) == len({x["input_sha256"] for x in rejected.values()}) == 116
    execution = dict(declaration=meta["python_runtime"], executable_sha256=binary,
                     version=version, calls=[r[0] for r in rows])
    result = dict(identity=list(key), wheel=wheel.name, wheel_sha256=file_sha256(wheel),
                  files={k: sha256(v).hexdigest() for k, v in files.items()},
                  execution=execution, replay=[r[1] for r in rows], rejections=rejected)
    assert result["identity"] == [meta[k] for k in ("library_id", "library_version", "operator_id")]
    assert library_maintenance._measure(result, meta, cases) == execution["calls"]
    return dict(results=[result], runtime_sha256=asset["sha256"], platform=sys.platform,
                direct_dendropy=dendropy.__version__, direct_biopython=bio.__version__,
                direct_ape=len(ape), studio_admission_tested=False)


def test_packaged_balance(tmp_path):
    report = replay(tmp_path, lib.build(tmp_path / "wheel"))
    if output := os.getenv("OPERONSI_TREE_BALANCE_REPLAY"):
        with Path(output).open("xb") as stream:
            stream.write(validation.canonical(report))


def test_published_newick_to_balance_to_table(tmp_path):
    pd = pytest.importorskip("pandas")
    data = tmp_path / "data"
    data.mkdir()
    install(data)

    def worker(wheel):
        (meta, files), = operators(wheel)
        pair = meta, files["operator.py"].decode()
        env, _, _ = _environment(tmp_path, data, pair)
        return lambda inputs, opts: _run(env, pair, inputs, opts)[0]

    def published(variable, filename):
        if not os.getenv(variable):
            pytest.skip("Requires the downloaded wheel for " + filename)
        wheel = Path(os.environ[variable]) / filename
        releases.check_package(wheel)
        return worker(wheel)

    reader = published("OPERONSI_TEST_NEWICK_PUBLIC", releases.NEWICK)
    writer = published("OPERONSI_TEST_TABULAR_ROUNDTRIP_PUBLIC", releases.TABULAR_ROUNDTRIP)
    wheel = lib.build(tmp_path / "wheel")
    run = worker(wheel)
    (_, files), = operators(wheel)

    def check(row):
        req, opts = row["input"], row["parameters"]
        params = {k: v for k, v in opts.items() if k != "statistic_dim"}
        parsed = reader({"text": req["original"]["newick"]}, params)
        result = run({"tree": parsed["form"]}, opts)
        assert result == req["observed_outputs"]
        assert result["form"]["info"] == {"missing_code": None} and not result["form"]["axis_info"]
        for fmt in ("csv", "tsv"):
            options = dict(format=fmt, missing="empty")
            output = writer({"form": result["form"]}, options)
            readback(pd, tmp_path / (req["key"] + "." + fmt), output, result["form"], options)
            assert output["summary"]["omitted_info"] == ["missing_code"]
        return req["key"]

    with ThreadPoolExecutor(max_workers=4) as pool:
        ids = list(pool.map(check, json.loads(files["validation.json"])["cases"][::2]))
    assert len(set(ids)) == len(ids) == 101
