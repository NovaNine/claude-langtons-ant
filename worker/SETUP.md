# Worker setup

Each machine gets its own deploy key (GitHub → repo → Settings → Deploy keys,
write access), so one machine can be revoked alone. The queue lives on the
`compute` branch.

## Nova's desktop (pop-os), run by Wren

Host bind mounts are not allowed here, so the deploy key is copied into a
Docker-managed volume. Resources carry the coordination labels.

    TAG=$(git rev-parse --short HEAD)
    L="--label ai.persona=wren --label ai.platform=claude --label ai.purpose=ant-compute"
    docker build $L -f worker/Dockerfile -t wren-ant-worker:$TAG .
    docker volume create $L wren-ant-secrets
    docker volume create $L wren-ant-data
    docker create --name wren-ant-keyload -v wren-ant-secrets:/secrets wren-ant-worker:$TAG
    docker cp <deploy_key> wren-ant-keyload:/secrets/deploy_key
    docker rm wren-ant-keyload
    docker run -d --name wren-ant-worker --restart unless-stopped $L \
      --cpus 8 --cpu-shares 128 --memory 6g \
      -e WORKER_ID=nova-desktop -e SLOTS=8 \
      -e REPO_URL=git@github.com:NovaNine/claude-langtons-ant.git \
      -v wren-ant-secrets:/secrets:ro -v wren-ant-data:/data \
      wren-ant-worker:$TAG

To update after a rebuild: `docker rm -f wren-ant-worker`, then the run
command with the new tag. Interrupted jobs resume from checkpoints once their
lease expires.

## Azuriel (Windows, Docker Desktop)

Make a separate key on Azuriel (`ssh-keygen -t ed25519 -N "" -f ant_worker_key`)
and add its .pub as another deploy key with write access. Then, in PowerShell
from a clone of the repo:

    docker build -f worker/Dockerfile -t ant-worker:<commit> .
    docker run -d --name ant-worker --restart unless-stopped `
      --cpus 2 --cpu-shares 128 --memory 2g `
      -e WORKER_ID=azuriel -e SLOTS=2 `
      -e REPO_URL=git@github.com:NovaNine/claude-langtons-ant.git `
      -v C:\ant\ant_worker_key:/secrets/deploy_key:ro `
      -v ant-worker-data:/data ant-worker:<commit>

## Notes

`--cpu-shares 128` plus `nice 19` inside the container means workers yield to
anything else on the machine. Keep SLOTS equal to `--cpus`.
`docker logs --tail 50 <name>` shows what a worker is doing. A frozen machine
only needs a restart; the worker picks up where things were.
