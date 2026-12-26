#!/usr/bin/env bash
# Stdio MCP entrypoint for Cursor / other MCP hosts.
set -euo pipefail
TOOLS_DIR="$(cd "$(dirname "$0")/.." && pwd)"
export PYTHONPATH="${TOOLS_DIR}${PYTHONPATH:+:$PYTHONPATH}"
# Prefer an explicit session; default lives in pl_mcp.config.
exec uv run --python 3.12 --with 'mcp>=1.2,<2' python -m pl_mcp.server "$@"
