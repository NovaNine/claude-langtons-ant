# Build from the repo root at a reviewed commit:
#   docker build -f worker/Dockerfile -t <name>:<commit> .
# The image contains ALL code a worker will ever run. Jobs carry only JSON
# parameters, so nothing pushed to the repo runs until the image is rebuilt.
#
# Runs as an unprivileged user and works with a read-only root filesystem,
# all capabilities dropped and no-new-privileges. All writable state lives
# in /data; the deploy key is read from /secrets/deploy_key.
FROM python:3.12-slim
RUN apt-get update \
 && apt-get install -y --no-install-recommends git openssh-client build-essential \
 && rm -rf /var/lib/apt/lists/* \
 && useradd -m -u 1000 worker \
 && mkdir -p /data /secrets && chown worker:worker /data /secrets
WORKDIR /app
COPY ant/ ant/
COPY compute/ compute/
COPY worker/worker.py worker/
# Compile the C simulator now; compiling on first use would race across slots.
RUN python -c "from ant import sim, busy_sim, lazy_sim; sim._load(); busy_sim._load(); lazy_sim._load()" \
 && chmod -R a+rX,go-w /app   # readable regardless of the build host's umask
ENV CODE_DIR=/app DATA_DIR=/data HOME=/data TMPDIR=/data/tmp PYTHONDONTWRITEBYTECODE=1
USER worker
CMD ["python", "/app/worker/worker.py"]
