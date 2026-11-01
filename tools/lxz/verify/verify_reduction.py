"""独立 Python/Fraction 复算 C++ 精确降维证书；不调用其消元函数。"""
from pathlib import Path
from fractions import Fraction as F
from collections import deque
import argparse
import hashlib
import json
import time


def require(condition,message='exact verification failed'):
    if not condition:
        raise AssertionError(message)


def add(target, source, factor=F(1)):
    for index, value in source.items():
        result = target.get(index, F(0))+factor*value
        if result:
            target[index] = result
        else:
            target.pop(index, None)
    return target


def affine(data):
    out = {int(j): F(v) for j, v in data["terms"] if F(v)}
    if len(out) != len(data["terms"]):
        raise ValueError("noncanonical terms in certificate")
    if F(data["constant"]):
        out[-1] = F(data["constant"])
    return out


def exact_model(path):
    with open(path) as f:
        if f.readline().strip() != "LXZSDP 1":
            raise ValueError("invalid exact model")
        n, count, blocks, eq, nnz = map(int, f.readline().split())
        sizes = [tuple(map(int, f.readline().split())) for _ in range(blocks)]
        constant = F(f.readline().strip())
        objective = {j: F(v) for j, v in enumerate(f.readline().split()) if F(v)}
        if constant:
            objective[-1] = constant
        rows = [{-1: F(v)} if F(v) else {} for v in f.readline().split()]
        observed = 0
        for line in f:
            i, j, v = line.split()
            add(rows[int(i)], {int(j): F(v)})
            observed += 1
        if observed != nnz or len(rows) != count:
            raise ValueError("bad model length")
    return dict(n=n, blocks=sizes, eq=eq, rows=rows, objective=objective)


def substitute(row, reconstruction):
    result = {-1: row[-1]} if -1 in row else {}
    for j, value in row.items():
        if j >= 0:
            add(result, reconstruction[j], value)
    return result


def verify(original_path, reduced_path, certificate_path):
    start = time.monotonic()
    original, reduced = exact_model(original_path), exact_model(reduced_path)
    proof = json.loads(Path(certificate_path).read_text())
    if proof["format"] != "LXZ_COORDINATE_FACE_1" or proof["original_variables"] != original["n"]:
        raise ValueError("bad certificate header")
    basis, seen_eq, removed = {}, set(), set()
    pending = deque()
    equation_steps = 0
    for step in proof["steps"]:
        if step["kind"] == "remove":
            if pending:
                raise AssertionError("previous removed row not completely constrained")
            block, i = step["block"], step["coordinate"]
            size, offset = original["blocks"][block]
            if not 0 <= i < size or (block, i) in removed:
                raise AssertionError("invalid removed coordinate")
            row = dict(original["rows"][offset+i*size+i])
            for pivot, factor in step["factors"]:
                add(row, basis[pivot], -F(factor))
            if row:
                raise AssertionError("zero diagonal witness is false")
            removed.add((block, i))
            pending.extend(offset+i*size+j for j in range(size))
        elif step["kind"] == "equation":
            source = step["source_row"]
            if source >= original["eq"]:
                if pending or source in seen_eq:
                    raise AssertionError("invalid original equation sequence")
                seen_eq.add(source)
            elif not pending or pending.popleft() != source:
                raise AssertionError("unjustified added equality")
            row = dict(original["rows"][source])
            for pivot, factor in step["factors"]:
                add(row, basis[pivot], -F(factor))
            divisor, pivot = F(step["divisor"]), step["new_pivot"]
            if not divisor:
                raise AssertionError("zero elimination divisor")
            row = {j: value/divisor for j, value in row.items()}
            if row != affine(step["basis"]):
                raise AssertionError("elimination identity is false")
            if pivot < 0:
                if row:
                    raise AssertionError("dependent equation is nonzero")
            else:
                if pivot in basis or row.get(pivot) != 1 or max(row) != pivot:
                    raise AssertionError("invalid independent pivot")
                basis[pivot] = row
            equation_steps += 1
        else:
            raise ValueError("unknown certificate step")
    if pending or seen_eq != set(range(original["eq"], len(original["rows"]))):
        raise AssertionError("missing equality constraints")
    free = [j for j in range(original["n"]) if j not in basis]
    if proof["free_indices"] != free or len(free) != reduced["n"]:
        raise AssertionError("free variables do not match exact rank")
    reconstruction = [affine(row) for row in proof["reconstruction"]]
    if len(reconstruction) != original["n"]:
        raise AssertionError("wrong reconstruction length")
    for k, j in enumerate(free):
        if reconstruction[j] != {k: F(1)}:
            raise AssertionError("free-coordinate inverse is false")
    for row in basis.values():
        if substitute(row, reconstruction):
            raise AssertionError("reconstruction violates pivot equation")
    # 对所有原始等式完整检查，不以抽查替代。
    for row in original["rows"][original["eq"]:]:
        if substitute(row, reconstruction):
            raise AssertionError("original equality not preserved")
    at, block_index = 0, 0
    for k, (size, offset) in enumerate(original["blocks"]):
        retained = [i for i in range(size) if (k, i) not in removed]
        if retained != proof["retained_coordinates"][k]:
            raise AssertionError("retained coordinates are false")
        if retained:
            if reduced["blocks"][block_index] != (len(retained), at):
                raise AssertionError("wrong reduced block layout")
            block_index += 1
        for i in range(size):
            for j in range(size):
                row = substitute(original["rows"][offset+i*size+j], reconstruction)
                if i not in retained or j not in retained:
                    if row:
                        raise AssertionError("removed row is not zero after reconstruction")
        for i in retained:
            for j in retained:
                row = substitute(original["rows"][offset+i*size+j], reconstruction)
                if row != reduced["rows"][at]:
                    raise AssertionError("reduced matrix coefficient differs")
                at += 1
    if at != reduced["eq"] or reduced["eq"] != len(reduced["rows"]):
        raise AssertionError("extra/missing reduced constraints")
    if substitute(original["objective"], reconstruction) != reduced["objective"]:
        raise AssertionError("objective was changed")
    return dict(status="exact_verified", arithmetic="Python fractions.Fraction", original_variables=original["n"],
                equality_rank=len(basis), free_variables=len(free), removed_coordinates=len(removed),
                equation_steps_checked=equation_steps, original_equalities_checked=len(seen_eq),
                original_matrix_entries_checked=original["eq"], reduced_matrix_entries_checked=reduced["eq"],
                objective="exactly_preserved", seconds=time.monotonic()-start,
                scope="full finite exact proof replay and all coefficient identities; no floating point rank cutoff",
                model_sha256=hashlib.sha256(Path(original_path).read_bytes()).hexdigest(),
                certificate_sha256=hashlib.sha256(Path(certificate_path).read_bytes()).hexdigest())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("original", type=Path)
    ap.add_argument("reduced", type=Path)
    ap.add_argument("certificate", type=Path)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    result = verify(args.original, args.reduced, args.certificate)
    text = json.dumps(result, indent=2)
    if args.output:
        args.output.write_text(text)
    print(text)
