#!/usr/bin/env python3
"""Programmatic LOC counter for AUDIT_STATE.md debt tracking (WEFT-Epidemiology).

Covers EVERY pilot/*.py file. Categories:
  - core_stat_non_exempt: Pillar-1 engine + CP0 MDE/abort/kinship/distance/component logic
    (`weft_epi_core.py`, `cp0_power_core.py`) and the parity evaluation harness (`cp0_verify_parity.py`;
    it is NOT the O.J.R.-exempted null/oracle driver, so it is counted conservatively).
  - exempt_ojr_42c55d2: ONLY the two Gate-4 comparators (`cp0_baselines.py`) and the CP0 real-genome
    null/oracle diagnostic driver (`cp0_null_panel.py`).
  - io_bookkeeping: everything else (download, verification probes, genotype extraction, split I/O driver,
    registry writer, this counter). Unknown new files default to core_stat_non_exempt (fail-safe).
"""

from __future__ import annotations

import ast
import io
import json
import tokenize
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
PILOT_DIR = REPO_ROOT / "pilot"
OUT_JSON = REPO_ROOT / "results" / "cp0_loc_count.json"

CORE_STAT_NON_EXEMPT = {"weft_epi_core.py", "cp0_power_core.py", "cp0_verify_parity.py"}
EXEMPT_DIAG_COMPARATORS = {"cp0_baselines.py", "cp0_null_panel.py"}
IO_BOOKKEEPING = {"cp0_fetch_data.py", "cp0_verify_datasets.py", "cp0_mtb_genotypes.py", "cp0_splits_and_power.py",
                  "cp0_write_registry.py", "cp0_loc_count.py"}


def count_nonblank_noncomment(path: Path) -> int:
    """Logical source lines: non-blank, non-comment, excluding module/class/function docstrings (AST-exact)."""
    src = path.read_text()
    tree = ast.parse(src)
    doc_lines: set[int] = set()
    for node in [tree, *ast.walk(tree)]:
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and node.body:
            first = node.body[0]
            if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant) and isinstance(first.value.value, str):
                doc_lines.update(range(first.lineno, first.end_lineno + 1))
    code_lines: set[int] = set()
    for tok in tokenize.generate_tokens(io.StringIO(src).readline):
        if tok.type in (tokenize.COMMENT, tokenize.NL, tokenize.NEWLINE, tokenize.INDENT, tokenize.DEDENT, tokenize.ENDMARKER):
            continue
        code_lines.update(range(tok.start[0], tok.end[0] + 1))
    return len(code_lines - doc_lines)


def main() -> None:
    by_file = {}
    core_non_exempt = 0
    exempt_diag = 0
    io_bookkeeping = 0
    for py in sorted(PILOT_DIR.glob("*.py")):
        loc = count_nonblank_noncomment(py)
        if py.name in CORE_STAT_NON_EXEMPT:
            cat = "core_stat_non_exempt"
            core_non_exempt += loc
        elif py.name in EXEMPT_DIAG_COMPARATORS:
            cat = "exempt_ojr_42c55d2"
            exempt_diag += loc
        elif py.name in IO_BOOKKEEPING:
            cat = "io_bookkeeping"
            io_bookkeeping += loc
        else:
            cat = "core_stat_non_exempt (unclassified default)"
            core_non_exempt += loc
        by_file[py.name] = {"category": cat, "loc": loc}

    out = {
        "core_stat_eval_loc_non_exempt": core_non_exempt,
        "core_stat_hard_cap": 500,
        "within_core_cap": core_non_exempt <= 500,
        "red_trigger_loc_cap": core_non_exempt > 500,
        "exempt_ojr_pass0_loc": exempt_diag,
        "io_bookkeeping_loc": io_bookkeeping,
        "by_file": by_file,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
