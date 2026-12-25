#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"

tmp1="$(mktemp)"
tmp2="$(mktemp)"
trap 'rm -f "$tmp1" "$tmp2"' EXIT

python3 -B verify.py > "$tmp1"
python3 -B verify.py > "$tmp2"

cmp -s "$tmp1" "$tmp2" || { echo "ERROR: non-deterministic verifier output" >&2; exit 1; }
h1="$(sha256sum "$tmp1" | awk '{print $1}')"
cat "$tmp1"

pyc_count="$(find . -name '*.pyc' -o -name '__pycache__' | wc -l | tr -d ' ')"
if [ "$pyc_count" != "0" ]; then
  echo "ERROR: PYC_COUNT=$pyc_count" >&2
  exit 1
fi

leak_hits="$( (grep -rnE '(ghp_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}|sk-[A-Za-z0-9]{20,}|AKIA[0-9A-Z]{16}|/global/homes/|/pscratch/|@users\.noreply|xhuang6@)' \
  --exclude-dir=.git --exclude=verify.sh . 2>/dev/null || true) | wc -l | tr -d ' ')"
if [ "$leak_hits" != "0" ]; then
  echo "ERROR: LEAK_HITS=$leak_hits" >&2
  exit 1
fi

echo "DETERMINISM_SHA256=$h1"
echo "PYC_COUNT=$pyc_count"
echo "LEAK_HITS=$leak_hits"
