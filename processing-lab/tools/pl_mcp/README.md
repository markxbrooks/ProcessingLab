# ProcessingLab MCP adapter (read-only)

Local **stdio** MCP server that wraps existing `tools/headtohead` diagnostics
for agent workflows. It does **not** launch PROCESS runs and never writes the
frozen PROFILE HOLDOUT end-gate.

## Tools

| Tool | Purpose |
| --- | --- |
| `list_runs` | `processing_*` products under `$PL_SESSION/xds` |
| `get_frozen_holdout` | Frozen end-gate identity (`processing_20261206_205443`) |
| `summarize_run` | `process.json` quality + artifact flags |
| `summarize_profile_holdout` | `profile_holdout.py` on `profile_fit.csv[.gz]` |
| `summarize_profile_residuals` | `profile_residual.py` on `profile_shoeboxes/` |
| `compare_to_baseline` | Candidate vs **frozen holdout** mate-proxy (baseline fixed) |

## Environment

| Variable | Default |
| --- | --- |
| `PL_SESSION` | `~/Downloads/thaumatin_9_1-processinglab/session_20261204_headtohead` |
| `PL_FROZEN_HOLDOUT` | `processing_20261206_205443` |
| `CCP4_PYTHON` | `ccp4-python` |

## Connect in Cursor

Project config: [`.cursor/mcp.json`](../../../.cursor/mcp.json). Reload MCP
servers (Cursor Settings → MCP) after checkout. The entry runs:

```bash
processing-lab/tools/pl_mcp/run_server.sh
```

Smoke-test outside Cursor:

```bash
cd processing-lab/tools
PYTHONPATH=. uv run --python 3.12 --with 'mcp>=1.2,<2' python -c '
from pl_mcp import workflows
print(workflows.list_runs(limit=3)["n"])
print(workflows.get_frozen_holdout()["tag"])
'
```

## Policy

- Read-only: no `ProcessingLab run`, no CONTROL edits, no MTZ writes.
- Frozen holdout is baseline-only for `compare_to_baseline`.
- Headline merge quality still uses Aimless / scale-cmb — never IMAGE_Rmeas
  vs XDS CORRECT.
- Add write / run-control tools only with explicit approval gates later.
