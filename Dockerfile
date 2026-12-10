FROM python:3.12-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    REACTION_DB_PATH=/app/data/reactions.db

WORKDIR /app

# System libraries needed by RDKit 2D drawing / font rendering
RUN apt-get update && apt-get install -y --no-install-recommends \
    libxrender1 \
    libxext6 \
    libexpat1 \
    && rm -rf /var/lib/apt/lists/*

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY app/ ./app/
COPY etl/ ./etl/
COPY static/ ./static/
COPY scripts/ ./scripts/
COPY pytest.ini README.md ./

# Make /app/data writable by non-root containers (e.g. Hugging Face Spaces uid=1000)
RUN chmod +x /app/scripts/entrypoint.sh && mkdir -p /app/data && chmod -R 777 /app/data

EXPOSE 7860 8000

HEALTHCHECK --interval=30s --timeout=5s --start-period=15s --retries=3 \
  CMD python3 -c "import os, urllib.request; port = os.getenv('PORT') or ('7860' if os.getenv('SPACE_ID') else '8000'); urllib.request.urlopen(f'http://127.0.0.1:{port}/api/v1/health')" || exit 1

ENTRYPOINT ["/app/scripts/entrypoint.sh"]
