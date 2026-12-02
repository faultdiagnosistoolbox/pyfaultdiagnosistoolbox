#!/bin/sh
# Builds macOS wheels for all Python versions in VERSIONS, and the sdist.
# Run from the repo root:  ./build_scripts/macos_build.sh
set -e

# Python versions to build for (minor versions of Python 3)
VERSIONS="12 13 14 15"

# Minimum macOS version the wheels support (otherwise the wheel gets tagged with the
# build machine's macOS version and cannot be installed on older systems)
export MACOSX_DEPLOYMENT_TARGET=11.0

# Create build venvs if necessary
for v in $VERSIONS; do
    if [ ! -d "build_envs/env3$v" ]; then
        python3.$v -m venv "build_envs/env3$v"
        "build_envs/env3$v/bin/python" -m pip install -U pip build
    fi
done

# Build wheels
for v in $VERSIONS; do
    echo "=== Building wheel for Python 3.$v ==="
    "build_envs/env3$v/bin/python" -m build --wheel
done

# Source distribution (platform independent, built once here).
# Built from a clean export of the committed files (HEAD) so that untracked
# local files never end up in the sdist.
echo "=== Building sdist ==="
SDIST_SRC=$(mktemp -d)
git archive HEAD | tar -x -C "$SDIST_SRC"
last_version=${VERSIONS##* }
"build_envs/env3$last_version/bin/python" -m build --sdist -o dist "$SDIST_SRC"
rm -rf "$SDIST_SRC"

# Cleanup
# rm -rf build_envs
