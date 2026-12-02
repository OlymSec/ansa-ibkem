#!/usr/bin/env python3
"""
Reproduce the Plantard constants in red.h and the precomputed NTT tables in
ntt_precomp_tables.inc for ANSA1.

This is the q = 8380417, N = 1024 analogue of ansa1/ntt_prec.py, with the
primitive 2N-th root fixed to psi = 2736569 by design.
"""

from __future__ import annotations

import argparse
import re
import sys
from dataclasses import dataclass
from pathlib import Path


UINT64_MOD = 1 << 64


@dataclass(frozen=True)
class PlantardConstants:
    q: int
    shift: int
    red_r: int
    alpha: int
    scale: int
    convert_factor: int
    inv_factor: int


@dataclass(frozen=True)
class NTTTables:
    n: int
    q: int
    psi: int
    inv_n: int
    root: list[int]
    root_inv: list[int]
    mont_qinv: int
    mont_r: int
    mont_r2: int
    mont_inv_n: int
    mont_root: list[int]
    mont_root_inv: list[int]


def bit_reverse(x: int, width: int) -> int:
    y = 0
    for _ in range(width):
        y = (y << 1) | (x & 1)
        x >>= 1
    return y


def encode_const(value: int, q: int) -> int:
    return (((value % q) << 64) + q - 1) // q


def red(a: int, b: int, q: int, shift: int, red_r: int) -> int:
    c = (a * b * red_r) & (UINT64_MOD - 1)
    return ((((c >> shift) + 1) * q) >> shift) % q


def build_plantard_constants(q: int, shift: int) -> PlantardConstants:
    red_r = pow(q, -1, UINT64_MOD)
    alpha = red(1, 1, q, shift, red_r)
    scale = pow(alpha, -1, q)
    convert_factor = encode_const(scale, q)
    inv_factor = encode_const((scale * scale) % q, q)
    return PlantardConstants(
        q=q,
        shift=shift,
        red_r=red_r,
        alpha=alpha,
        scale=scale,
        convert_factor=convert_factor,
        inv_factor=inv_factor,
    )


def build_tables(n: int, q: int, psi: int, plantard: PlantardConstants) -> NTTTables:
    if n <= 0 or (n & (n - 1)) != 0:
        raise ValueError("n must be a positive power of two")
    if pow(psi, n, q) != q - 1 or pow(psi, 2 * n, q) != 1:
        raise ValueError(f"psi={psi} is not a primitive {2 * n}-th root modulo q={q}")

    width = n.bit_length() - 1
    inv_n_plain = pow(n, -1, q)

    root = [0] * n
    root_inv = [0] * n
    mont_root = [0] * n
    mont_root_inv = [0] * n
    mont_r = (1 << 32) % q
    mont_r2 = (mont_r * mont_r) % q
    mont_qinv = pow(q, -1, 1 << 32)

    for k in range(1, n):
        exponent = bit_reverse(k, width)
        zeta = pow(psi, exponent, q)
        zeta_inv = pow(zeta, -1, q)

        if k == 1:
            root_value = (plantard.scale * zeta) % q
            root_inv_value = (plantard.alpha * inv_n_plain * zeta_inv) % q
        else:
            root_value = zeta
            root_inv_value = zeta_inv

        root[k] = encode_const(root_value, q)
        root_inv[k] = encode_const(root_inv_value, q)
        mont_root[k] = (zeta * mont_r) % q
        mont_root_inv[k] = (zeta_inv * mont_r) % q

    inv_n = encode_const((plantard.alpha * inv_n_plain) % q, q)

    return NTTTables(
        n=n,
        q=q,
        psi=psi,
        inv_n=inv_n,
        root=root,
        root_inv=root_inv,
        mont_qinv=mont_qinv,
        mont_r=mont_r,
        mont_r2=mont_r2,
        mont_inv_n=inv_n_plain,
        mont_root=mont_root,
        mont_root_inv=mont_root_inv,
    )


def parse_macro_int(text: str, name: str) -> int:
    match = re.search(rf"^#define\s+{re.escape(name)}\s+([0-9]+)(?:ULL)?\s*$", text, re.M)
    if not match:
        raise ValueError(f"missing macro {name}")
    return int(match.group(1))


def parse_scalar(text: str, name: str) -> int:
    match = re.search(rf"static const uint64_t {re.escape(name)} = ([0-9]+)ULL", text)
    if not match:
        raise ValueError(f"missing scalar {name}")
    return int(match.group(1))


def parse_u64_array(text: str, name: str) -> list[int]:
    pattern = rf"static const uint64_t {re.escape(name)}\[(?:ANSA1_N|1024)\] = \{{(.*?)\}};"
    match = re.search(pattern, text, re.S)
    if not match:
        raise ValueError(f"missing array {name}")
    return [int(x) for x in re.findall(r"\b\d+(?=ULL\b)|\b0\b", match.group(1))]


def parse_u32_macro(text: str, name: str) -> int:
    match = re.search(rf"^#define\s+{re.escape(name)}\s+([0-9]+)U?\s*$", text, re.M)
    if not match:
        raise ValueError(f"missing macro {name}")
    return int(match.group(1))


def parse_i32_scalar(text: str, name: str) -> int:
    match = re.search(rf"static const int32_t {re.escape(name)} = ([0-9]+)", text)
    if not match:
        raise ValueError(f"missing scalar {name}")
    return int(match.group(1))


def parse_i32_array(text: str, name: str) -> list[int]:
    pattern = rf"static const int32_t {re.escape(name)}\[(?:ANSA1_N|1024)\] = \{{(.*?)\}};"
    match = re.search(pattern, text, re.S)
    if not match:
        raise ValueError(f"missing array {name}")
    return [int(x) for x in re.findall(r"\b\d+\b", match.group(1))]


def verify_sources(
    plantard: PlantardConstants,
    tables: NTTTables,
    red_header: Path,
    tables_file: Path,
) -> list[str]:
    errors: list[str] = []

    red_text = red_header.read_text(encoding="ascii")
    for name, want in {
        "RED_PLANTARD_R": plantard.red_r,
        "RED_PLANTARD_SHIFT": plantard.shift,
        "RED_PLANTARD_CONVERT_FACTOR": plantard.convert_factor,
        "RED_PLANTARD_INV_FACTOR": plantard.inv_factor,
    }.items():
        have = parse_macro_int(red_text, name)
        if have != want:
            errors.append(f"{name}: source={have} generated={want}")

    tables_text = tables_file.read_text(encoding="ascii")
    have_inv_n = parse_scalar(tables_text, "inv_n")
    if have_inv_n != tables.inv_n:
        errors.append(f"inv_n: source={have_inv_n} generated={tables.inv_n}")

    for name, want in [("root", tables.root), ("root_inv", tables.root_inv)]:
        have = parse_u64_array(tables_text, name)
        if have != want:
            for idx, (lhs, rhs) in enumerate(zip(have, want)):
                if lhs != rhs:
                    errors.append(f"{name}[{idx}]: source={lhs} generated={rhs}")
                    break
            if len(have) != len(want):
                errors.append(f"{name}: source_len={len(have)} generated_len={len(want)}")

    for name, want in {
        "ANSA1_MONT_QINV": tables.mont_qinv,
        "ANSA1_MONT_R": tables.mont_r,
        "ANSA1_MONT_R2": tables.mont_r2,
    }.items():
        have = parse_u32_macro(tables_text, name)
        if have != want:
            errors.append(f"{name}: source={have} generated={want}")

    have_mont_inv_n = parse_i32_scalar(tables_text, "mont_inv_n")
    if have_mont_inv_n != tables.mont_inv_n:
        errors.append(
            f"mont_inv_n: source={have_mont_inv_n} generated={tables.mont_inv_n}"
        )

    for name, want in [
        ("mont_root", tables.mont_root),
        ("mont_root_inv", tables.mont_root_inv),
    ]:
        have = parse_i32_array(tables_text, name)
        if have != want:
            for idx, (lhs, rhs) in enumerate(zip(have, want)):
                if lhs != rhs:
                    errors.append(f"{name}[{idx}]: source={lhs} generated={rhs}")
                    break
            if len(have) != len(want):
                errors.append(f"{name}: source_len={len(have)} generated_len={len(want)}")

    return errors


def format_red_macros(plantard: PlantardConstants) -> str:
    return "\n".join(
        [
            f"#define RED_PLANTARD_R {plantard.red_r}ULL",
            f"#define RED_PLANTARD_SHIFT {plantard.shift}",
            f"#define RED_PLANTARD_CONVERT_FACTOR {plantard.convert_factor}ULL",
            f"#define RED_PLANTARD_INV_FACTOR {plantard.inv_factor}ULL",
        ]
    )


def format_u64_array(name: str, values: list[int], cols: int) -> str:
    lines = [f"static const uint64_t {name}[{len(values)}] = {{"]
    for start in range(0, len(values), cols):
        chunk = ", ".join(f"{value}ULL" for value in values[start : start + cols])
        suffix = "," if start + cols < len(values) else ""
        lines.append(f"  {chunk}{suffix}")
    lines.append("};")
    return "\n".join(lines)


def format_i32_array(name: str, values: list[int], cols: int) -> str:
    lines = [f"static const int32_t {name}[{len(values)}] = {{"]
    for start in range(0, len(values), cols):
        chunk = ", ".join(str(value) for value in values[start : start + cols])
        suffix = "," if start + cols < len(values) else ""
        lines.append(f"  {chunk}{suffix}")
    lines.append("};")
    return "\n".join(lines)


def emit_tables_file(plantard: PlantardConstants, tables: NTTTables, cols: int) -> str:
    return "\n".join(
        [
            "/* Generated by ntt_prec.py. */",
            f"/* n={tables.n}, q={tables.q}, psi={tables.psi}, "
            f"shift={plantard.shift}, alpha={plantard.alpha}, scale={plantard.scale}. */",
            "",
            f"static const uint64_t inv_n = {tables.inv_n}ULL;",
            "",
            format_u64_array("root", tables.root, cols),
            "",
            format_u64_array("root_inv", tables.root_inv, cols),
            "",
            f"#define ANSA1_MONT_QINV {tables.mont_qinv}U",
            f"#define ANSA1_MONT_R {tables.mont_r}U",
            f"#define ANSA1_MONT_R2 {tables.mont_r2}U",
            "",
            f"static const int32_t mont_inv_n = {tables.mont_inv_n};",
            "",
            format_i32_array("mont_root", tables.mont_root, cols),
            "",
            format_i32_array("mont_root_inv", tables.mont_root_inv, cols),
            "",
        ]
    )


def emit_fragment(plantard: PlantardConstants, tables: NTTTables, cols: int) -> str:
    return "\n".join(
        [
            "/* Generated by ntt_prec.py. */",
            format_red_macros(plantard),
            "",
            emit_tables_file(plantard, tables, cols),
        ]
    )


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Reproduce ANSA1 Plantard constants and precomputed NTT tables."
    )
    parser.add_argument("--n", type=int, default=1024, help="ring dimension")
    parser.add_argument("--q", type=int, default=8380417, help="prime modulus")
    parser.add_argument("--psi", type=int, default=2736569, help="primitive 2n-th root")
    parser.add_argument("--shift", type=int, default=32, help="Plantard shift")
    parser.add_argument("--red-header", default="red.h", help="path to red.h")
    parser.add_argument(
        "--tables-file",
        default="ntt_precomp_tables.inc",
        help="path to the generated NTT tables include",
    )
    parser.add_argument("--verify", action="store_true", help="compare against source files")
    parser.add_argument(
        "--emit-tables",
        action="store_true",
        help="emit ntt_precomp_tables.inc contents",
    )
    parser.add_argument(
        "--emit-fragment",
        action="store_true",
        help="emit both red.h macros and NTT tables as one C fragment",
    )
    parser.add_argument("--cols", type=int, default=6, help="array columns in emitted C")
    parser.add_argument("-o", "--output", help="write emitted output to a file")
    return parser


def main() -> int:
    args = build_arg_parser().parse_args()
    if args.emit_tables and args.emit_fragment:
        raise SystemExit("choose at most one of --emit-tables or --emit-fragment")

    plantard = build_plantard_constants(args.q, args.shift)
    tables = build_tables(args.n, args.q, args.psi, plantard)

    report_lines = [
        f"q = {args.q}",
        f"n = {args.n}",
        f"psi = {tables.psi}",
        f"RED_PLANTARD_R = {plantard.red_r}",
        f"RED_PLANTARD_SHIFT = {plantard.shift}",
        f"Plantard alpha = {plantard.alpha}",
        f"Plantard scale = {plantard.scale}",
        f"RED_PLANTARD_CONVERT_FACTOR = {plantard.convert_factor}",
        f"RED_PLANTARD_INV_FACTOR = {plantard.inv_factor}",
        f"ANSA1_MONT_QINV = {tables.mont_qinv}",
        f"ANSA1_MONT_R = {tables.mont_r}",
        f"ANSA1_MONT_R2 = {tables.mont_r2}",
        f"mont_inv_n = {tables.mont_inv_n}",
    ]

    if args.verify:
        errors = verify_sources(
            plantard,
            tables,
            Path(args.red_header),
            Path(args.tables_file),
        )
        if errors:
            report_lines.append("verification: FAILED")
            report_lines.extend(f"  {error}" for error in errors)
            print("\n".join(report_lines))
            return 1
        report_lines.append("verification: OK")

    payload = None
    if args.emit_tables:
        payload = emit_tables_file(plantard, tables, args.cols)
    elif args.emit_fragment:
        payload = emit_fragment(plantard, tables, args.cols)

    if payload is not None:
        if args.output:
            Path(args.output).write_text(payload, encoding="ascii")
        else:
            sys.stdout.write(payload)
        print("\n".join(report_lines), file=sys.stderr)
    elif args.output:
        raise SystemExit("--output requires --emit-tables or --emit-fragment")
    else:
        print("\n".join(report_lines))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
