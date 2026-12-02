#!/bin/sh
# Builds the macOS wheel and the sdist, and tests the wheel on all Python versions in VERSIONS.
# Run from the repo root:  ./build_scripts/macos_build.sh
#
# The extension is built against the Python stable ABI (abi3), so a single wheel, built with
# the oldest version in VERSIONS, works for all of them.
set -e
ROOT=$(pwd)

# Python versions (minor versions of Python 3). The wheel is built with the first one
# and tested on all of them.
VERSIONS="12 13 14 15"
BUILD_VERSION=${VERSIONS%% *}

# Minimum macOS version the wheels support (otherwise the wheel gets tagged with the
# build machine's macOS version and cannot be installed on older systems)
export MACOSX_DEPLOYMENT_TARGET=11.0

# Create build venvs if necessary, and make sure build tools are installed
for v in $VERSIONS; do
    if [ ! -d "build_envs/env3$v" ]; then
        python3.$v -m venv "build_envs/env3$v"
    fi
    "build_envs/env3$v/bin/python" -m pip install -q -U pip build pytest
done

# Build the wheel
echo "=== Building wheel with Python 3.$BUILD_VERSION ==="
WHEEL_DIR=$(mktemp -d)
"build_envs/env3$BUILD_VERSION/bin/python" -m build --wheel -o "$WHEEL_DIR"
WHEEL=$(ls "$WHEEL_DIR"/*.whl)

# Test the wheel on all Python versions (run from a temp dir so the installed wheel,
# not the source tree, is tested)
TEST_DIR=$(mktemp -d)
cp -r tests "$TEST_DIR"
for v in $VERSIONS; do
    echo "=== Testing wheel on Python 3.$v ==="
    "build_envs/env3$v/bin/python" -m pip install -q "$WHEEL"  # installs dependencies
    "build_envs/env3$v/bin/python" -m pip install -q --force-reinstall --no-deps "$WHEEL"
    (cd "$TEST_DIR" && "$ROOT/build_envs/env3$v/bin/python" -m pytest -q tests)
done
rm -rf "$TEST_DIR"

mkdir -p dist
mv "$WHEEL" dist/
rm -rf "$WHEEL_DIR"

# Source distribution (platform independent, built once here).
# Built from a clean export of the committed files (HEAD) so that untracked
# local files never end up in the sdist.
echo "=== Building sdist ==="
SDIST_SRC=$(mktemp -d)
git archive HEAD | tar -x -C "$SDIST_SRC"
"build_envs/env3$BUILD_VERSION/bin/python" -m build --sdist -o dist "$SDIST_SRC"
rm -rf "$SDIST_SRC"

# Cleanup
# rm -rf build_envs
