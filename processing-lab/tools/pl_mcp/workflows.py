"""Read-only wrappers around ProcessingLab headtohead diagnostics."""

from __future__ import annotations

import json
import os
import re
import subprocess
from pathlib import Path
from typing import Any

from . import config


def _ccp4_python() -> str:
    return os.environ.get("CCP4_PYTHON", "ccp4-python")


def _run_tool(script: str, args: list[str], timeout: int = 300) -> str:
    cmd = [_ccp4_python(), str(config.HEADTOHEAD / script), *args]
    try:
        proc = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
    except FileNotFoundError as e:
        raise RuntimeError(
            f"cannot run {_ccp4_python()!r}; set CCP4_PYTHON if needed"
        ) from e
    out = (proc.stdout or "") + (("\n" + proc.stderr) if proc.stderr else "")
    if proc.returncode != 0:
        raise RuntimeError(
            f"{script} exit {proc.returncode}\n{out[-4000:]}"
        )
    return out.strip()


def _read_json(path: Path) -> dict[str, Any] | None:
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text())
    except json.JSONDecodeError:
        return None


def _quality_bits(process_json: dict[str, Any] | None) -> dict[str, Any]:
    if not process_json:
        return {}
    q = process_json.get("quality") or {}
    total = q.get("total") or {}
    counts = q.get("counts") or {}
    return {
        "rmeas_pct": total.get("rmeas_pct"),
        "cc_half_pct": total.get("cc_half_pct"),
        "mean_isigma": total.get("mean_i_over_sigma") or total.get("mean_isigma"),
        "outlier_status": q.get("outlier_rejection_status"),
        "rejected_misfits": counts.get("rejected_misfit_observations"),
        "invalid_sigma": counts.get("invalid_sigma_observations"),
    }


def list_runs(limit: int = 40) -> dict[str, Any]:
    """List processing_* products under the session xds/ directory."""
    root = config.xds_dir()
    if not root.is_dir():
        return {"session": str(config.session_root()), "error": f"missing {root}"}
    frozen = config.FROZEN_HOLDOUT_TAG
    runs = []
    for p in sorted(root.glob("processing_*"), key=lambda x: x.name, reverse=True):
        if not p.is_dir():
            continue
        pj = _read_json(p / "process.json")
        mtz = p / "correct.mtz"
        runs.append(
            {
                "tag": p.name,
                "path": str(p),
                "is_frozen_holdout": p.name == frozen,
                "has_correct_mtz": mtz.is_file(),
                "has_profile_fit": (p / "profile_fit.csv").is_file()
                or (p / "profile_fit.csv.gz").is_file(),
                "has_shoeboxes": (p / "profile_shoeboxes").is_dir(),
                "quality": _quality_bits(pj),
                "mtime": int(p.stat().st_mtime),
            }
        )
        if len(runs) >= limit:
            break
    return {
        "session": str(config.session_root()),
        "frozen_holdout": frozen,
        "frozen_path": str(config.frozen_holdout_dir()),
        "n": len(runs),
        "runs": runs,
    }


def get_frozen_holdout() -> dict[str, Any]:
    """Identity and gate notes for the frozen PROFILE HOLDOUT end-gate."""
    d = config.frozen_holdout_dir()
    notes = config.session_root() / "notes" / "pl_xdsrun_holdout"
    verdict = None
    if (notes / "verdict.txt").is_file():
        verdict = (notes / "verdict.txt").read_text()[:2000]
    elif (notes / "NOTES.md").is_file():
        verdict = (notes / "NOTES.md").read_text()[:2000]
    return {
        "tag": config.FROZEN_HOLDOUT_TAG,
        "path": str(d),
        "exists": d.is_dir(),
        "read_only": True,
        "has_correct_mtz": (d / "correct.mtz").is_file(),
        "has_profile_fit_gz": (d / "profile_fit.csv.gz").is_file(),
        "has_profile_fit": (d / "profile_fit.csv").is_file(),
        "notes_dir": str(notes) if notes.is_dir() else None,
        "verdict_excerpt": verdict,
        "policy": (
            "Frozen end-gate for PROFILE HOLDOUT. MCP tools never write here. "
            "compare_to_baseline always uses this product as baseline."
        ),
    }


def summarize_run(run: str) -> dict[str, Any]:
    """Summarize one processing_* product from process.json / process.md."""
    d = config.resolve_run(run)
    pj = _read_json(d / "process.json")
    md = (d / "process.md").read_text()[:3000] if (d / "process.md").is_file() else None
    status = None
    if md:
        m = re.search(r"\*\*Status:\*\*\s*(\w+)", md)
        if m:
            status = m.group(1)
    return {
        "tag": d.name,
        "path": str(d),
        "is_frozen_holdout": d.name == config.FROZEN_HOLDOUT_TAG,
        "status": status,
        "quality": _quality_bits(pj),
        "artifacts": {
            "correct.mtz": (d / "correct.mtz").is_file(),
            "profile_fit.csv": (d / "profile_fit.csv").is_file(),
            "profile_fit.csv.gz": (d / "profile_fit.csv.gz").is_file(),
            "profile_shoeboxes": (d / "profile_shoeboxes").is_dir(),
            "mosaic_trace.csv": (d / "mosaic_trace.csv").is_file(),
        },
        "process_md_excerpt": md,
    }


def _profile_fit_path(run_dir: Path) -> Path:
    for name in ("profile_fit.csv", "profile_fit.csv.gz"):
        p = run_dir / name
        if p.is_file():
            return p
    raise FileNotFoundError(f"no profile_fit.csv[.gz] in {run_dir}")


def summarize_profile_holdout(run: str, dmax: float = 6.0) -> dict[str, Any]:
    """Run profile_holdout.py on a run's profile_fit.csv (+ correct.mtz)."""
    d = config.resolve_run(run)
    csv_path = _profile_fit_path(d)
    # gzipped CSV: decompress to a temp beside the tool if needed
    work_csv = csv_path
    tmp = None
    if csv_path.suffix == ".gz":
        import gzip
        import tempfile

        tmp = tempfile.NamedTemporaryFile(
            prefix="pl_profile_fit_", suffix=".csv", delete=False
        )
        with gzip.open(csv_path, "rb") as src, open(tmp.name, "wb") as dst:
            dst.write(src.read())
        work_csv = Path(tmp.name)
    args = [str(work_csv), "--dmax", str(dmax)]
    mtz = d / "correct.mtz"
    if mtz.is_file():
        args.extend(["--mtz", str(mtz)])
    try:
        text = _run_tool("profile_holdout.py", args, timeout=600)
    finally:
        if tmp is not None:
            Path(tmp.name).unlink(missing_ok=True)
    return {
        "run": d.name,
        "csv": str(csv_path),
        "dmax": dmax,
        "output": text,
    }


def summarize_profile_residuals(
    run: str, deep: bool = True, max_print: int = 8
) -> dict[str, Any]:
    """Run profile_residual.py on a run's profile_shoeboxes/ directory."""
    d = config.resolve_run(run)
    shoebox = d / "profile_shoeboxes"
    if not shoebox.is_dir():
        raise FileNotFoundError(f"no profile_shoeboxes/ in {d}")
    args = [str(shoebox), "--max-print", str(max_print)]
    if deep:
        args.append("--deep")
    text = _run_tool("profile_residual.py", args, timeout=600)
    return {"run": d.name, "shoeboxes": str(shoebox), "deep": deep, "output": text}


def compare_to_baseline(
    candidate: str, dmax: float = 6.0
) -> dict[str, Any]:
    """Compare a candidate run's held-out profile fit to the frozen holdout.

    Baseline is always the frozen holdout tag (read-only). Candidate may be
    any other processing_* product that has profile_fit.csv[.gz].
    """
    frozen = config.frozen_holdout_dir()
    if not frozen.is_dir():
        raise FileNotFoundError(f"frozen holdout missing: {frozen}")
    cand = config.resolve_run(candidate)
    if cand.resolve() == frozen.resolve():
        raise ValueError(
            "candidate must differ from frozen holdout; "
            f"got {cand.name}"
        )

    base = summarize_profile_holdout(frozen.name, dmax=dmax)
    cand_sum = summarize_profile_holdout(cand.name, dmax=dmax)

    def _mate_line(text: str) -> str | None:
        for line in text.splitlines():
            if "mate" in line.lower() or "proxy" in line.lower() or "summation" in line.lower():
                return line.strip()
        # fall back: first non-empty after header
        for line in text.splitlines():
            if line.strip():
                return line.strip()
        return None

    return {
        "baseline": {
            "tag": frozen.name,
            "read_only": True,
            "summary_line": _mate_line(base["output"]),
            "output": base["output"],
        },
        "candidate": {
            "tag": cand.name,
            "summary_line": _mate_line(cand_sum["output"]),
            "output": cand_sum["output"],
        },
        "dmax": dmax,
        "gate_note": (
            "Promote only with independent cause + held-out improve; "
            "this tool reports diagnostics and does not change CONTROL."
        ),
    }
