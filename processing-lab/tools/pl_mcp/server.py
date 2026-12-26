#!/usr/bin/env python3
"""ProcessingLab MCP server (stdio, read-only).

Exposes diagnostics around headtohead tools without launching PROCESS runs
or mutating the frozen PROFILE HOLDOUT end-gate.

    uv run --python 3.12 --with 'mcp>=1.2,<2' python -m processing-lab... 

Prefer the launcher script:

    processing-lab/tools/pl_mcp/run_server.sh
"""

from __future__ import annotations

import json
import sys
from typing import Any

from mcp.server.fastmcp import FastMCP

from . import config, workflows

mcp = FastMCP(
    "processinglab",
    instructions=(
        "Read-only ProcessingLab diagnostics for the thaumatin head-to-head "
        "session. Frozen PROFILE HOLDOUT end-gate is "
        f"{config.FROZEN_HOLDOUT_TAG} and must not be written. Prefer "
        "list_runs → summarize_* → compare_to_baseline. Never IMAGE_Rmeas "
        "vs XDS CORRECT; Aimless/scale-cmb headlines for merge quality."
    ),
)


def _ok(payload: Any) -> str:
    return json.dumps(payload, indent=2, default=str)


def _err(exc: BaseException) -> str:
    return json.dumps({"error": f"{type(exc).__name__}: {exc}"}, indent=2)


@mcp.tool()
def list_runs(limit: int = 40) -> str:
    """List processing_* runs under the session xds/ directory (newest first).

    Marks the frozen holdout. Read-only.
    """
    try:
        return _ok(workflows.list_runs(limit=limit))
    except Exception as e:  # noqa: BLE001 — surface to MCP client
        return _err(e)


@mcp.tool()
def get_frozen_holdout() -> str:
    """Return the frozen PROFILE HOLDOUT end-gate path and gate notes.

    Always read-only; compare_to_baseline uses this as baseline.
    """
    try:
        return _ok(workflows.get_frozen_holdout())
    except Exception as e:  # noqa: BLE001
        return _err(e)


@mcp.tool()
def summarize_run(run: str) -> str:
    """Summarize one processing_* product (process.json quality + artifacts).

    Args:
        run: Tag like processing_20261206_174847, or an absolute path.
    """
    try:
        return _ok(workflows.summarize_run(run))
    except Exception as e:  # noqa: BLE001
        return _err(e)


@mcp.tool()
def summarize_profile_holdout(run: str, dmax: float = 6.0) -> str:
    """Held-out I vs IPR mate-proxy from profile_fit.csv (profile_holdout.py).

    Args:
        run: processing_* tag or path that has profile_fit.csv[.gz].
        dmax: Low-res cutoff in Å for the mate-proxy shell (default 6).
    """
    try:
        return _ok(workflows.summarize_profile_holdout(run, dmax=dmax))
    except Exception as e:  # noqa: BLE001
        return _err(e)


@mcp.tool()
def summarize_profile_residuals(
    run: str, deep: bool = True, max_print: int = 8
) -> str:
    """Shoebox residual map R=D-(B+kP) via profile_residual.py.

    Args:
        run: processing_* tag with profile_shoeboxes/.
        deep: Pass --deep for stratum breakdowns (default true).
        max_print: How many example boxes to print.
    """
    try:
        return _ok(
            workflows.summarize_profile_residuals(
                run, deep=deep, max_print=max_print
            )
        )
    except Exception as e:  # noqa: BLE001
        return _err(e)


@mcp.tool()
def compare_to_baseline(candidate: str, dmax: float = 6.0) -> str:
    """Compare a candidate run's profile_holdout summary to the frozen holdout.

    Baseline is always the frozen end-gate (read-only). Does not promote
    CONTROL changes.

    Args:
        candidate: processing_* tag to evaluate (must not be the frozen tag).
        dmax: Mate-proxy low-res cutoff in Å.
    """
    try:
        return _ok(workflows.compare_to_baseline(candidate, dmax=dmax))
    except Exception as e:  # noqa: BLE001
        return _err(e)


def main() -> None:
    # Ensure package imports work when launched as a script path.
    mcp.run(transport="stdio")


if __name__ == "__main__":
    # Allow `python server.py` by fixing sys.path to the tools/ parent.
    tools_dir = config.REPO_ROOT / "processing-lab" / "tools"
    if str(tools_dir) not in sys.path:
        sys.path.insert(0, str(tools_dir))
    main()
