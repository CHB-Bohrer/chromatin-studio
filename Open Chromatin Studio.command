#!/bin/sh
set -eu
studio_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
cd "$studio_dir"
if [ -x "$studio_dir/.venv/bin/python" ]; then
    studio_python="$studio_dir/.venv/bin/python"
elif tutorial_env=$(python3 tools/paths.py --get tutorial_env 2>/dev/null) && [ -x "$tutorial_env/sim-env/bin/python" ]; then
    studio_python="$tutorial_env/sim-env/bin/python"   # folder set in local_paths.yaml
else
    studio_python=python3
fi
if ! "$studio_python" -c 'import numpy, scipy' >/dev/null 2>&1; then
    echo "Install the local environment first; see README.md for setup instructions."
    exit 1
fi
exec "$studio_python" run.py --open "$@"
