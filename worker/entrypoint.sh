#!/bin/sh
# Runs as root only long enough to install the deploy key with safe
# permissions, then drops to the unprivileged "worker" user.
set -e
mkdir -p /home/worker/.ssh /data
cp /secrets/deploy_key /home/worker/.ssh/id_ed25519
chmod 700 /home/worker/.ssh && chmod 600 /home/worker/.ssh/id_ed25519
chown -R worker:worker /home/worker/.ssh /data
export GIT_SSH_COMMAND="ssh -i /home/worker/.ssh/id_ed25519 -o StrictHostKeyChecking=accept-new"
exec setpriv --reuid=worker --regid=worker --init-groups \
     env HOME=/home/worker python /app/worker/worker.py
