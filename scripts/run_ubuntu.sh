#!/usr/bin/env bash
set -euo pipefail

# One-command runner for Ubuntu (native Python venv, no Docker required)
# Usage:
#   ./scripts/run_ubuntu.sh           # Seed starter + 10k ORD reactions (first run) and start server on :8000
#   LOAD_ORD=0 ./scripts/run_ubuntu.sh # Fast start with starter dataset only
#   PORT=8080 ./scripts/run_ubuntu.sh  # Custom port

PORT="${PORT:-8000}"
LOAD_ORD="${LOAD_ORD:-1}"

if [ ! -d ".venv" ]; then
  echo "[1/4] Creating Python virtual environment (.venv)..."
  python3 -m venv .venv
fi

source .venv/bin/activate

echo "[2/4] Installing dependencies..."
pip install --quiet --upgrade pip
pip install --quiet -r requirements.txt

if [ ! -f "data/reactions.db" ]; then
  echo "[3/4] Initializing reaction database..."
  python3 -m etl.seed_sample
  if [ "$LOAD_ORD" = "1" ]; then
    echo "      Downloading & indexing ~10,230 public ORD/USPTO reactions..."
    python3 -m etl.ord_loader --preset all
  fi
else
  echo "[3/4] Existing database found at data/reactions.db (skipping initial seed)."
fi

echo "[4/4] Starting Reaction Search Web UI on http://0.0.0.0:${PORT}"
exec uvicorn app.main:app --host 0.0.0.0 --port "$PORT"
