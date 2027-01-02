"""Stage self-contained rooted tree statistics per docs/protocol/operator-library.md."""

import argparse
import ast
from hashlib import sha256
import json
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    sys.path.insert(0, str(ROOT))

from operonsi import _form_info
from operonsi.capsules import documentation, validation
from operonsi.capsules.sources import check_imports
from operonsi.graphs.bindings import validate_declaration
from operonsi.libraries.manifest import operator_declaration
from operonsi.libraries.package import build_library_wheel
from scripts.build_operator_runtime import runtime_declaration


LIBRARY = {"name": "operonsi-tree-balance", "version": "1.0.0"}
SOURCES = ROOT / "library" / "tree_balance"
METHODS = {"tree_balance": "Rooted tree balance"}
MEASUREMENTS = {
    "tree_balance": "0008cb9180e172db69fa49590880fc4296e4d905f819a7afd4b9c22bd1857ab8"
}


def source(name):
    if name not in METHODS:
        raise ValueError("Unknown tree balance operator")
    body = (SOURCES / "tree_balance.py").read_text(encoding="utf-8")
    check_imports(ast.parse(body), assets=())
    return body.encode("utf-8")


def declaration(name):
    fields = {}
    for statement in ast.parse(source(name)).body:
        if isinstance(statement, ast.Assign) and len(statement.targets) == 1:
            target = statement.targets[0]
            if isinstance(target, ast.Name) and target.id in {"PARAMETERS", "INPUTS", "OUTPUTS"}:
                fields[target.id.lower()] = ast.literal_eval(statement.value)
    return dict(id="tree_balance." + name, title=METHODS[name], entry=name + ".operator.run",
                **fields, **runtime_declaration())


def metadata(name):
    meta = operator_declaration(declaration(name), LIBRARY)
    validate_declaration(meta)
    return meta


def description(name, meta):
    key = LIBRARY["name"], LIBRARY["version"], meta["operator_id"]
    purpose = dict(zh="统计指定根下树的形状。", en="Measure tree balance from the supplied root.")
    zh = ("接收节点表，要求 parent、branch_length、is_leaf 列。按字段轴编码解码唯一父节点，根的父节点为空。"
          "可转置，可带 depth 列和轴注释。允许原始表或未标明表示，检查深度、连通性、叶标志和编码。"
          "根长为零或空，其余长度可缺失，已知长度须非负。统计只计边数。至少两个叶节点。"
          "依次给出叶数、内部节点数、叶深度总和 Sackin 和恰有两个叶孩子且无其他孩子的内部节点数。"
          "严格二叉树有三个以上或恰好三个叶时另给出 Colless 和除以 (n-1)(n-2)/2 后的值。"
          "日志另记是否严格二叉。汇总移除输入编码和注释。表格导出丢失日志。不检验根的生物学意义或显著性。")
    en = ("Require a node table with parent, branch_length, is_leaf and optional depth. The field encoder maps "
          "parent labels to codes. A null parent specifies the sole root. Accept transposition, bound annotations "
          "and raw, table or unspecified representation. Validate connectivity, depths, flags and codes. "
          "Accept missing lengths, zero or absent root length and nonnegative known lengths. Count edges only. "
          "Require two or more leaves. Report tip count, internal count, Sackin sum of leaf depths and cherries "
          "with exactly two children both leaves. For strictly binary trees with at least three tips add Colless "
          "and its ratio to (n-1)(n-2)/2. Log binary status. Drop encodings and annotations on aggregation. "
          "Export loses the log. No inference on rooting or significance.")
    hints = {
        "node_dim": dict(zh="节点轴，默认 node。", en="Node dimension, default node."),
        "field_dim": dict(zh="字段轴，默认 field。", en="Field dimension, default field."),
        "statistic_dim": dict(zh="统计量轴，默认 statistic。", en="Statistic dimension, default statistic."),
    }
    properties = {"representation", "transform", "encoders", "method", "normal_score", "lower", "upper",
                  "ploidy", "alphabet"}
    writes = {"missing_code"}
    actions = dict(depends=properties | {"missing_code"}, writes=writes, updates=set(), removes=properties-writes)
    return documentation._markdown(key, meta, (purpose, dict(zh=zh, en=en), hints), actions, set(), _form_info.catalog())


def build(out, measurements=SOURCES):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        stage = Path(tmp) / "tree_balance"
        stage.mkdir()
        for filename in ("LICENSE", "NOTICE"):
            (stage / filename).write_bytes((ROOT / filename).read_bytes())
        items = []
        for name in METHODS:
            dest = stage / name
            dest.mkdir(parents=True)
            item = declaration(name)
            meta = metadata(name)
            code = source(name).decode("utf-8")
            key = LIBRARY["name"], LIBRARY["version"], item["id"]
            evidence = (Path(measurements) / name / "validation.json").read_bytes()
            if sha256(evidence).hexdigest() != MEASUREMENTS[name]:
                raise ValueError(f"Unrecognized tree balance measurements for {name}")
            records = json.loads(evidence)["cases"]
            if len(records) != 202 or any(case["conclusion"] != "pass" for case in records):
                raise ValueError(f"Unresolved reference difference for {name}")
            files = {"operator.json": validation.canonical(meta), "operator.py": code.encode(),
                     "operator.md": description(name, meta).encode(), "validation.json": evidence}
            validation.check_files(key, (meta, code), files)
            for filename, body in files.items():
                (dest / filename).write_bytes(body)
            items.append(item)
        (stage / "library.json").write_bytes(validation.canonical(dict(library=LIBRARY, operators=items)))
        return Path(build_library_wheel(stage, out))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    print(build(parser.parse_args().out))
