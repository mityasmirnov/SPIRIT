# spiritqc image: docker build -f docker/Dockerfile -t ghcr.io/mityasmirnov/spiritqc:0.2.0 .   (tests: tag it :dev-local, see CONTRIBUTING.md)
FROM python:3.12-slim@sha256:5b5fe805d367f8f5a359ded6ab2652b7f9a206453ee6ee789c0045ba6ec15016
RUN apt-get update && apt-get install -y --no-install-recommends procps && rm -rf /var/lib/apt/lists/*
COPY pyproject.toml README.md /src/
COPY docker/constraints.txt /constraints.txt
COPY src /src/src
RUN pip install --no-cache-dir --timeout 120 --retries 10 -c /constraints.txt /src && rm -rf /src
