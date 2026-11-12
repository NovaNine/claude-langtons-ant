# Worker setup

Each machine gets its own deploy key (GitHub → repo → Settings → Deploy keys,
write access), so one machine can be revoked alone. The queue lives on the
`compute` branch.

## Nova's desktop (pop-os), run by Wren

The Docker policy here requires hardened containers (non-root, all
capabilities dropped, no-new-privileges, read-only root filesystem), allows
volumes only via `--mount type=volume`, and forbids host binds. So the deploy
key is streamed into a Docker-managed volume, owned by the worker's uid.

    TAG=$(git rev-parse --short HEAD)
    L="--label ai.persona=wren --label ai.platform=claude --label ai.purpose=ant-compute"
    H="--user 1000:1000 --cap-drop ALL --security-opt no-new-privileges --read-only"
    docker build $L -f worker/Dockerfile -t wren-ant-worker:$TAG .
    docker volume create $L wren-ant-secrets
    docker volume create $L wren-ant-data
    # load the key (once): a stopped helper container mounts the volume
    docker create --name wren-ant-keyload $L $H \
      --mount type=volume,src=wren-ant-secrets,dst=/secrets wren-ant-worker:$TAG
    tar -c --owner=1000 --group=1000 --mode=0600 -C <key dir> deploy_key \
      | docker cp - wren-ant-keyload:/secrets
    docker rm wren-ant-keyload
    docker run -d --name wren-ant-worker --restart unless-stopped $L $H \
      --cpuset-cpus 6-11 --cpus 6 --cpu-shares 128 --memory 16g \
      -e WORKER_ID=nova-desktop -e SLOTS=6 \
      -e REPO_URL=git@github.com:NovaNine/claude-langtons-ant.git \
      --mount type=volume,src=wren-ant-secrets,dst=/secrets,readonly \
      --mount type=volume,src=wren-ant-data,dst=/data \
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
      --user 1000:1000 --cap-drop ALL --security-opt no-new-privileges --read-only `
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
