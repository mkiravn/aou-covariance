#!/bin/bash
# Batch task for scripts/dsub_stage.py: pull a run's inputs from its mirror, run one notebook, push results back.
# Env: RUN NB CODE_GS STATUS_GS PULL PUSH WAIT_FOR WAIT_HOURS BIN_GS AOUCOV_GIT_SHA
set -uo pipefail
export HOME=${JOB_HOME:-/mnt/data/home}
mkdir -p "$HOME/bin" "$HOME/aucov_runs" "$HOME/repo"
mark() { echo "$(date -u +%FT%TZ) $2" | gcloud storage cp - "$STATUS_GS/$RUN.$NB.$1" >/dev/null; }
command -v gcloud >/dev/null || { echo "image has no gcloud"; exit 2; }
mark running "$(hostname)"

if [ -n "${WAIT_FOR:-}" ]; then
  end=$(( $(date +%s) + ${WAIT_HOURS:-36} * 3600 ))
  for w in $WAIT_FOR; do
    until gcloud storage ls "$STATUS_GS/$w.done" "$STATUS_GS/$w.failed" >/dev/null 2>&1; do
      [ "$(date +%s)" -gt "$end" ] && { echo "gave up waiting for $w"; break; }
      sleep 60
    done
    echo "upstream $w finished"
  done
fi

gcloud storage cp "$CODE_GS" "$HOME/code.tgz" && tar xzf "$HOME/code.tgz" -C "$HOME/repo" || { mark failed "code"; exit 1; }
if [ -n "${BIN_GS:-}" ]; then gcloud storage cp "$BIN_GS/*" "$HOME/bin/" && chmod +x "$HOME/bin/"*; fi
# PULL / PUSH: space-separated "gs://src|local_dest" pairs; a missing source is skipped (require_ready decides)
for p in $PULL; do
  src=${p%%|*}; dst=${p#*|}; dst=${dst/#\~/$HOME}; mkdir -p "$dst"
  gcloud storage rsync -r "$src" "$dst" >/dev/null 2>&1 && echo "pulled $src" || echo "not in bucket: $src"
done

cd "$HOME/repo"
python3 -m aoucov --run "$RUN" nb "$NB" --force
rc=$?
for p in $PUSH; do
  src=${p%%|*}; src=${src/#\~/$HOME}; dst=${p#*|}
  if [ -d "$src" ]; then gcloud storage rsync -r "$src" "$dst"; elif [ -f "$src" ]; then gcloud storage cp "$src" "$dst"; fi
done
if [ $rc -eq 0 ]; then mark done ok; else mark failed "exit $rc"; fi
exit $rc
