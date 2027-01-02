"""Calculate rooted topology statistics under docs/protocol/operator.md."""

from math import isfinite


def _text(x):
    return type(x) is str and bool(x.strip()) and x.isprintable()


def _number(x):
    return ((type(x) is float and isfinite(x)) or
            (type(x) is int and abs(x) <= 1.7976931348623157e308 and int(float(x)) == x))


def _matrix(form, a, b):
    if not isinstance(form, dict) or set(form) != {"dims", "labels", "data", "info", "axis_info"}:
        raise ValueError("Expected a numeric Form")
    dims, data, labels = form["dims"], form["data"], form["labels"]
    info, axes = form["info"], form["axis_info"]
    if (a == b or dims not in ([a, b], [b, a]) or not isinstance(labels, dict) or set(labels) != {a, b}
            or not isinstance(info, dict) or info.get("missing_code", False) is not None
            or not isinstance(axes, dict) or not axes.keys() <= {a, b}):
        raise ValueError("Require two declared dimensions and a null missing value marker")
    if (not isinstance(data, list) or not data or not isinstance(data[0], list) or not data[0]
            or any(not isinstance(row, list) or len(row) != len(data[0])
                   or any(x is not None and not _number(x) for x in row) for row in data)):
        raise ValueError("Expected a rectangular finite numeric table")
    allowed = {"missing_code", "representation", "encoders"}
    reserved = allowed | {"transform", "method", "normal_score", "lower", "upper", "ploidy", "alphabet"}
    if "representation" in info:
        valid = ("raw", "table")
        if info["representation"] not in valid:
            raise ValueError("Unsupported representation")
    ordered = {}
    for axis, size in zip(dims, (len(data), len(data[0])), strict=True):
        mapping = labels[axis]
        if (not isinstance(mapping, dict) or len(mapping) != size
                or any(not _text(k) or type(j) is not int for k, j in mapping.items())
                or set(mapping.values()) != set(range(size))):
            raise ValueError("Require one distinct label per position")
        ordered[axis] = sorted(mapping, key=mapping.get)
        if not isinstance(axes.get(axis, []), list):
            raise ValueError("Expected a list of axis annotation names")
        for k in axes.get(axis, []):
            if (not _text(k) or k in reserved or k in allowed or not isinstance(info.get(k), list)
                    or len(info[k]) != size or any(v is not None and type(v) not in (bool, str)
                                                  and not _number(v) for v in info[k])):
                raise ValueError("Invalid or repeated annotation")
            allowed.add(k)
    if (reserved - allowed) & info.keys():
        raise ValueError("Incompatible value properties")
    if any(isinstance(info[k], list) for k in info.keys()-allowed):
        raise ValueError("Unbound axis annotation")
    matrix = data if dims[0] == a else list(zip(*data, strict=True))
    return ordered[a], ordered[b], matrix


def _shape(form, node, field):
    labels, fields, data = _matrix(form, node, field)
    required = {"parent", "branch_length", "is_leaf"}
    if set(fields) not in (required, required | {"depth"}):
        raise ValueError("Require parent, branch_length, is_leaf and optional depth")
    encoders = form["info"].get("encoders")
    if (not isinstance(encoders, dict) or set(encoders) != {field}
            or not isinstance(encoders[field], dict) or set(encoders[field]) != {"parent"}
            or "parent" in form["axis_info"].get(field, [])):
        raise ValueError("Require a single parent encoder bound to the field dimension")
    codes = encoders[field]["parent"]
    if (not isinstance(codes, dict) or not codes or not codes.keys() <= set(labels)
            or any(type(c) is not int for c in codes.values()) or len(set(codes.values())) != len(codes)):
        raise ValueError("Parent codes must map distinct node names to distinct integers")
    pos = {k: i for i, k in enumerate(labels)}
    decode = {c: pos[k] for k, c in codes.items()}
    idx = {k: fields.index(k) for k in fields}
    n = len(labels)
    children = [[] for _ in labels]
    roots = []
    for i, row in enumerate(data):
        code, length = row[idx["parent"]], row[idx["branch_length"]]
        if code is None:
            if length not in (None, 0):
                raise ValueError("Root length must be missing or zero")
            roots.append(i)
        else:
            if int(code) != code or code not in decode or decode[code] == i:
                raise ValueError("Unknown parent code or self-parent")
            if length is not None and length < 0:
                raise ValueError("Require nonnegative known branch lengths")
            children[decode[code]].append(i)
    if len(roots) != 1:
        raise ValueError("Require exactly one root")
    if set(decode.values()) != {i for i, group in enumerate(children) if group}:
        raise ValueError("The encoder must name exactly the parent nodes")
    walk = [(roots[0], 0)]
    for i, depth in walk:
        if data[i][idx["is_leaf"]] != int(not children[i]):
            raise ValueError("Leaf flag disagrees with the parent links")
        if "depth" in idx and data[i][idx["depth"]] != depth:
            raise ValueError("Depth disagrees with the parent links")
        walk.extend((child, depth+1) for child in children[i])
    if len(walk) != n:
        raise ValueError("Disconnected or cyclic tree")
    sizes = [0]*n
    binary = True
    cherries = sackin = colless = 0
    for i, depth in reversed(walk):
        group = children[i]
        if not group:
            sizes[i] = 1
            sackin += depth
            continue
        sizes[i] = sum(sizes[j] for j in group)
        if len(group) == 2:
            left, right = group
            cherries += int(not children[left] and not children[right])
            colless += abs(sizes[left]-sizes[right])
        else:
            binary = False
    n_tips = sizes[roots[0]]
    if n_tips < 2:
        raise ValueError("Require at least two leaves")
    values = dict(n_tips=n_tips, n_internal=n-n_tips, sackin=sackin, cherries=cherries)
    if binary and n_tips >= 3:
        values.update(colless=colless, normalized_colless=(2*colless)/((n_tips-1)*(n_tips-2)))
    return values, binary


INPUTS = {"tree": "form"}
OUTPUTS = {"form": "form", "summary": "json"}
PARAMETERS = {
    "node_dim": {"type": "string", "required": False},
    "field_dim": {"type": "string", "required": False},
    "statistic_dim": {"type": "string", "required": False},
}


def run(inputs, params):
    if (not isinstance(inputs, dict) or inputs.keys() != INPUTS.keys() or not isinstance(params, dict)
            or not params.keys() <= PARAMETERS.keys() or not all(map(_text, params.values()))):
        raise ValueError("Expected one tree and declared dimension names")
    axis = params.get("statistic_dim", "statistic")
    if axis == "value":
        raise ValueError("The statistic axis must be distinct from value")
    values, binary = _shape(inputs["tree"], params.get("node_dim", "node"), params.get("field_dim", "field"))
    labels = {axis: {name: i for i, name in enumerate(values)}, "value": {"value": 0}}
    form = dict(dims=[axis, "value"], labels=labels, data=[[v] for v in values.values()],
                info={"missing_code": None}, axis_info={})
    return dict(form=form, summary=dict(**values, binary=binary))
