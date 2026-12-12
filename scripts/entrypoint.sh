#!/usr/bin/env bash
set -euo pipefail

PORT="${PORT:-8000}"
AUTO_LOAD_ORD="${AUTO_LOAD_ORD:-1}"
DB_FILE="${REACTION_DB_PATH:-/app/data/reactions.db}"

mkdir -p "$(dirname "$DB_FILE")"

if [ ! -f "$DB_FILE" ]; then
  echo "[entrypoint] Seeding starter literature reactions into $DB_FILE ..."
  python3 -m etl.seed_sample
  if [ "$AUTO_LOAD_ORD" = "1" ]; then
    echo "[entrypoint] Loading ~10k public ORD/USPTO reactions in background..."
    (python3 -m etl.ord_loader --preset all || true) &
  fi
fi

exec uvicorn app.main:app --host 0.0.0.0 --port "$PORT"
