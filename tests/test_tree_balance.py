"""Check rooted tree shape under docs/protocol/operator.md."""

from copy import deepcopy
from hashlib import sha256
from io import StringIO
import os
from pathlib import Path
import random
import subprocess
import tempfile

import pytest

from scripts import build_tree_balance_library as lib


NAME = "tree_balance"
LIMITS = {NAME: 1e-12}
ORIGINALS = Path(__file__).with_name("tree_distance_originals.R")
REFERENCE = Path(__file__).with_name("tree_balance_reference.R")
PIN = "e98ae3de9e2f645962f01cd1e622296cb2a08180f9de3e112c5cbaa5cdd248ea"
FIELDS = ["parent", "branch_length", "depth", "is_leaf"]
STATS = ["n_tips", "n_internal", "sackin", "cherries", "binary", "colless", "normalized_colless"]


def program(name):
    scope = {}
    exec(lib.source(name), scope)
    return scope["run"]


def _table(a, b, rows, cols, data, transposed=False):
    labels = {a: {k: j for j, k in enumerate(rows)}, b: {k: j for j, k in enumerate(cols)}}
    return dict(dims=[b, a] if transposed else [a, b], labels=labels, info={"missing_code": None},
                axis_info={}, data=[list(r) for r in zip(*data, strict=True)] if transposed else data)


def _tree(text, idx, a, b):
    from Bio import Phylo

    tree = Phylo.read(StringIO(text), "newick")
    nodes = list(tree.find_clades(order="postorder"))
    names = {q: q.name if q.name is not None else "Internal"+str(j) for j, q in enumerate(nodes)}
    parents = {child: parent for parent in nodes for child in parent.clades}
    keys = list(dict.fromkeys(names[parents[q]] for q in nodes if q in parents))
    rng = random.Random(434+idx)
    fields = FIELDS.copy()
    if idx % 3 == 1:
        rng.shuffle(nodes)
        rng.shuffle(fields)
    if idx % 9 == 7:
        fields.remove("depth")
    codes = dict(zip(keys, range(len(keys)))) if idx % 4 != 2 else {k: 5*j+2 for j, k in enumerate(keys)}
    data = []
    for q in nodes:
        values = [codes[names[parents[q]]] if q in parents else None, q.branch_length,
                  len(tree.get_path(q)), int(q.is_terminal())]
        data.append([values[FIELDS.index(key)] for key in fields])
    frame = _table(a, b, [names[k] for k in nodes], fields, data, idx % 5 == 2)
    frame["info"]["encoders"] = {b: {"parent": codes}}
    if idx % 7 == 1:
        frame["axis_info"][a] = ["origin"]
        frame["info"]["origin"] = ["item "+names[k] for k in nodes]
    return frame, [names[q] for q in nodes if q.is_terminal()]


def material(idx, key, text, **extra):
    a, b = ("节点", "attribute") if idx % 8 == 4 else ("node", "field")
    opts = {} if a == "node" else dict(node_dim=a, field_dim=b)
    if idx % 5 == 1:
        opts["statistic_dim"] = "shape"
    tree, order = _tree(text, idx, a, b)
    if idx % 7 == 4:
        tree["info"]["representation"] = "table"
    if idx % 4 == 2:
        tree["info"]["note"] = "extra property"
    return key, {"tree": tree}, opts, dict(newick=text, tips=order, **extra)


def examples(name):
    rng = random.Random(933187)
    for i in range(96):
        n = 3+i % 25
        group = [f"L{j:02d}" for j in range(n)]
        if i == 1:
            group = ["(L00:1,L01:1)"]
        while len(group) > 1:
            size = min(len(group), rng.randint(2, 5)) if i % 3 == 2 else 2
            j = rng.randrange(len(group)-size+1)
            edges = []
            for k, node in enumerate(group[j:j+size]):
                if i % 4 == 3:
                    edges.append(node)
                else:
                    edges.append(node+":"+str(rng.randrange(0, 128)/16))
            group[j:j+size] = ["("+",".join(edges)+")"]
        yield material(i, f"grid_{i}", group[0]+";", source="generated")


def originals(name, raw):
    assert sha256(raw).hexdigest() == PIN
    for i, line in enumerate(raw.decode().splitlines()):
        key, method, text, ids, *values = line.split("\t")
        ids = ids.split("|")
        n = len(ids)
        names = [f"T{j+1:03d}" for j in range(n)]
        assert len(values) == n*n
        yield material(96+i, key, text, source="R datasets", data=key, linkage=method,
                       original_names=dict(zip(names, ids, strict=True)))


def direct(exe, cases):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/"trees.txt"
        path.write_bytes("".join(src["newick"]+"\n" for _, _, _, src in cases).encode())
        out = subprocess.check_output([exe, "--slave", "--vanilla", "-f", str(REFERENCE), "--args", str(path)])
    return {key: list(map(float, row.split())) for (key, *_), row in zip(cases, out.splitlines(), strict=True)}


def independent(name, inputs, opts):
    import dendropy
    from dendropy.calculate import treemeasure

    a, b = opts.get("node_dim", "node"), opts.get("field_dim", "field")
    f = inputs["tree"]
    names = sorted(f["labels"][a], key=f["labels"][a].get)
    data = f["data"] if f["dims"][0] == a else list(zip(*f["data"], strict=True))
    decode = {code: label for label, code in f["info"]["encoders"][b]["parent"].items()}
    parent = f["labels"][b]["parent"]
    nodes = {k: dendropy.Node(label=k) for k in names}
    roots = []
    for key, row in zip(names, data, strict=True):
        if row[parent] is None:
            roots.append(nodes[key])
        else:
            nodes[decode[row[parent]]].add_child(nodes[key])
    root, = roots
    tree = dendropy.Tree(seed_node=root, is_rooted=True)
    tips = [k for k in names if nodes[k].is_leaf()]
    groups = list(tree.internal_nodes())
    pairs = [x for x in groups if x.num_child_nodes() == 2]
    cherries = sum(all(child.is_leaf() for child in pair.child_node_iter()) for pair in pairs)
    binary = len(groups) == len(pairs)
    values = [len(tips), len(groups), treemeasure.sackin_index(tree, normalize=False), cherries, int(binary)]
    if binary and len(tips) >= 3:
        values += [treemeasure.colless_tree_imbalance(tree, normalize=False),
                   treemeasure.colless_tree_imbalance(tree, normalize="max")]
    return tips, values


def numbers(result):
    s = result["summary"]
    return [s[k] for k in STATS if k in s]


def check(name, result, opts, labels, target):
    values = numbers(result)
    assert len(values) == len(target) == (7 if target[4] and target[0] >= 3 else 5)
    assert values[:5] == target[:5] and target[0] == len(labels)
    assert type(result["summary"]["binary"]) is bool
    if len(target) == 7:
        assert values[5] == target[5]
    stats = [k for k in STATS[:len(target)] if k != "binary"]
    a = opts.get("statistic_dim", "statistic")
    frame = _table(a, "value", stats, ["value"], [[result["summary"][k]] for k in stats])
    assert set(result) == {"form", "summary"} and result["summary"].keys() == set(stats) | {"binary"}
    assert result["form"] == frame
    delta = max(abs(x-y) for x, y in zip(values, target, strict=True))
    assert delta <= LIMITS[name]
    return delta


def negatives(name):
    first = next(examples(name))
    _, clean, opts, _ = first
    tree = clean["tree"]
    base = tree["data"]
    fields = tree["labels"]["field"]
    parents = tree["info"]["encoders"]["field"]["parent"]
    root, = [j for j, r in enumerate(base) if r[fields["parent"]] is None]
    leaf, *others = [j for j, r in enumerate(base) if r[fields["is_leaf"]]]
    assert root == len(base)-1 and not opts

    def bad(key, path, value):
        item = deepcopy(clean)
        target = item
        for part in path[:-1]:
            target = target[part]
        target[path[-1]] = value
        return key, item, {}

    for arg in ("node_dim", "field_dim", "statistic_dim"):
        for i, value in enumerate(["", " ", "\n", False, None, 1, [], {}]):
            yield f"opt_{arg}_{i}", deepcopy(clean), {arg: value}
    for j, params in enumerate([{"node_dim": "field"}, {"field_dim": "node"}, {"node_dim": "absent"},
                                {"field_dim": "f"}, {"other": "junk"}]):
        yield f"arg_{j}", deepcopy(clean), params
    for port, frame in clean.items():
        a, b = frame["dims"]
        for j, (key, values) in enumerate([
                ("dims", [[a], [a, b, a], [a, a], [a, "other"], []]),
                ("labels", [{}, {a: {}}, {a: frame["labels"][a], b: {}}, []]),
                ("data", [[], [[]], [*frame["data"][:-1], []], frame["data"][:-1], frame["data"]*2]),
                ("axis_info", [{"other": []}, {a: {}}, {a: ["ghost"]}, {a: ["missing_code"]}]),
                ("info", [{}, {"missing_code": 0}, {"missing_code": None, "method": "rank"},
                          {"missing_code": None, "representation": "scaled"},
                          {"missing_code": None, "unknown": [1]}])]):
            for i, v in enumerate(values):
                yield bad(f"{port}_{j}_{i}", [port, key], v)
        for dim in frame["dims"]:
            label = next(iter(frame["labels"][dim]))
            for i, x in enumerate([-1, 999, None, False, "2", 0.5]):
                yield bad(f"label_{port}_{dim}_{i}", [port, "labels", dim, label], x)
        for j, x in enumerate(["0", False, [], {}]):
            yield bad(f"cell_{port}_{j}", [port, "data", 0, 1], x)
    for j, (idx, field, bad_values) in enumerate([
            (leaf, "parent", [None, 1.5, -4, 9, False, "x"]), (leaf, "branch_length", [-1, "x"]),
            (leaf, "depth", [None, -1, 0.5, 99]), (leaf, "is_leaf", [None, 0, -1, 0.99, 2]),
            (root, "parent", [0, 10, 0.1]), (root, "branch_length", [1, -1]),
            (root, "depth", [None, 1]), (root, "is_leaf", [1, None])]):
        for i, v in enumerate(bad_values):
            yield bad(f"tree_field_{j}_{i}", ["tree", "data", idx, fields[field]], v)
    label = next(iter(parents))
    for i, enc in enumerate([{}, {"node": {}}, {"field": {}}, {"field": {"other": parents}},
                             {"field": {"parent": {"ghost": 1}}}, {"field": {"parent": {}}},
                             {"field": {"parent": {label: True}}}, {"field": {"parent": {label: 0.5}}},
                             {"field": {"parent": {label: 0, "L00": 0}}},
                             {"field": {"parent": {**parents, "L00": 57}}},
                             {"field": {"branch_length": {"cat": 0}, "parent": parents}}]):
        yield bad(f"encoder_{i}", ["tree", "info", "encoders"], enc)
    item = deepcopy(clean)
    item["tree"]["info"]["parent"] = list(range(4))
    item["tree"]["axis_info"]["field"] = ["parent"]
    yield "ambiguous_annotation", item, {}
    for i, field in enumerate(FIELDS):
        item = deepcopy(clean)
        labels = item["tree"]["labels"]["field"]
        labels["irrelevant"] = labels.pop(field)
        yield f"wrong_field_{i}", item, {}
    for i, vals in enumerate(([-1, -1], [1.5, 1.5], [0.3, 0.7])):
        item = deepcopy(clean)
        item["tree"]["data"][leaf][3], item["tree"]["data"][root][3] = vals
        yield f"flags_{i}", item, {}
    item = deepcopy(clean)
    cycle = _table("node", "field", ["top", "a", "b", "x", "y"], ["parent", "branch_length", "is_leaf"],
                   [[None, None, 0], [0, 1, 1], [0, 1, 1], [2, 1, 0], [1, 1, 0]])
    cycle["info"]["encoders"] = {"field": {"parent": {"top": 0, "x": 1, "y": 2}}}
    item["tree"] = cycle
    yield "disconnected_cycle", item, {}
    yield "duplicate_output_axes", deepcopy(clean), {"statistic_dim": "value"}
    item = deepcopy(clean)
    item["tree"] = _tree("(L00:1);", 0, "node", "field")[0]
    yield "one_leaf", item, {}


def test_balance_preconditions():
    execute = program(NAME)
    ids = set()
    for key, inputs, params in negatives(NAME):
        copy = deepcopy((inputs, params))
        with pytest.raises(ValueError, match="."):
            execute(inputs, params)
        assert copy == (inputs, params)
        assert key not in ids
        ids.add(key)
    assert len(ids) == 116


def test_balance_dendropy():
    pytest.importorskip("dendropy")
    execute = program(NAME)
    for key, inputs, opts, src in examples(NAME):
        saved = deepcopy((inputs, opts))
        labels, target = independent(NAME, inputs, opts)
        assert labels == src["tips"]
        check(NAME, execute(inputs, opts), opts, labels, target)
        assert (inputs, opts) == saved


def test_balance_ape():
    exe = os.environ.get("OPERONSI_TREE_R")
    if not exe:
        pytest.skip("Direct ape check requires R")
    raw = subprocess.check_output([exe, "--slave", "--vanilla", "-f", str(ORIGINALS)])
    cases = [*examples(NAME), *originals(NAME, raw)]
    assert len(cases) == 101
    scores = direct(exe, cases)
    execute = program(NAME)
    for key, inputs, opts, src in cases:
        check(NAME, execute(inputs, opts), opts, src["tips"], scores[key])


def test_balance_small_trees():
    execute = program(NAME)
    for text, expected in [("(a,b);", [2, 1, 2, 1, True]),
                           ("(a,b,c);", [3, 1, 3, 0, False]),
                           ("((a),b);", [2, 2, 3, 0, False]),
                           ("(a,(b,c));", [3, 2, 5, 1, True, 1, 1]),
                           ("((a,b),(c,d));", [4, 3, 8, 2, True, 0, 0])]:
        _, f, opts, src = material(2, "example", text)
        check(NAME, execute(f, opts), opts, src["tips"], expected)
