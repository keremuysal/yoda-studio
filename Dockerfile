FROM python:3.12-slim

LABEL org.opencontainers.image.title="Yoda Studio" \
      org.opencontainers.image.description="Open-source biomolecular 3D visualization, structural bioinformatics, molecular docking, and trajectory analysis core library." \
      org.opencontainers.image.url="https://github.com/keremuysal/yoda-studio" \
      org.opencontainers.image.source="https://github.com/keremuysal/yoda-studio" \
      org.opencontainers.image.licenses="MIT" \
      org.opencontainers.image.version="3.1.0"

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1

WORKDIR /app

COPY pyproject.toml LICENSE README.md ./
COPY yoda_core ./yoda_core

RUN pip install --upgrade pip && pip install .

CMD ["python", "-c", "import yoda_core; print(f'Yoda Studio Core v{yoda_core.__version__} ready')"]
