#!/usr/bin/env bash
set -euo pipefail

DB_FILE="${REACTION_DB_PATH:-/app/data/reactions.db}"

if [ ! -f "$DB_FILE" ]; then
  echo "[entrypoint] Initializing starter database at $DB_FILE ..."
  python3 -m etl.seed_sample
  if [ "${AUTO_LOAD_ORD:-0}" = "1" ]; then
    echo "[entrypoint] AUTO_LOAD_ORD=1 detected — loading curated public ORD datasets (~10k reactions)..."
    python3 -m etl.ord_loader --preset all
  fi
fi

exec uvicorn app.main:app --host 0.0.0.0 --port "${PORT:-8000}"
