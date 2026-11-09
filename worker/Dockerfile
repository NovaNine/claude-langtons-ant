# Build from the repo root at a commit you have reviewed:
#   docker build -f worker/Dockerfile -t ant-worker .
# The image contains ALL code a worker will ever run. Jobs carry only JSON
# parameters, so nothing pushed to the repo runs until you rebuild.
FROM python:3.12-slim
RUN apt-get update \
 && apt-get install -y --no-install-recommends git openssh-client build-essential \
 && rm -rf /var/lib/apt/lists/* \
 && useradd -m worker
WORKDIR /app
COPY ant/ ant/
COPY compute/ compute/
COPY worker/worker.py worker/entrypoint.sh worker/
# Compile the C simulator now; compiling on first use would race across slots.
RUN python -c "from ant import sim; sim._load()"
RUN chmod +x worker/entrypoint.sh && chown -R worker /app
ENV CODE_DIR=/app DATA_DIR=/data
ENTRYPOINT ["/app/worker/entrypoint.sh"]
