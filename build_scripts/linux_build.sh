#!/bin/sh
# Builds the manylinux wheel inside the Docker image from Docker/Dockerfile_linux, and tests it
# on all Python versions in PY_VERSIONS.
# Build the images (see header of Docker/Dockerfile_linux), then from the repo root:
#   docker run --rm -v `pwd`:/fdt_build build_fdt_arm
#   docker run --rm --platform=linux/amd64 -v `pwd`:/fdt_build build_fdt_x86
#
# The extension is built against the Python stable ABI (abi3), so a single wheel, built with
# the first version in PY_VERSIONS, works for all of them.
set -e

RAW_DIR=/tmp/raw_wheels
REPAIRED_DIR=/tmp/repaired_wheels
PY_VERSIONS=${PY_VERSIONS:-"cp312-cp312 cp313-cp313 cp314-cp314 cp315-cp315"}
BUILD_VERSION=${PY_VERSIONS%% *}

# Build and repair the wheel
echo "=== Building wheel with $BUILD_VERSION ==="
rm -rf "$RAW_DIR" "$REPAIRED_DIR"
"/opt/python/$BUILD_VERSION/bin/python" -m build --wheel -o "$RAW_DIR"
auditwheel repair "$RAW_DIR"/*.whl -w "$REPAIRED_DIR"
WHEEL=$(ls "$REPAIRED_DIR"/*.whl)

# Test the wheel on all Python versions (run from a temp dir so the installed wheel,
# not the source tree, is tested)
TEST_DIR=$(mktemp -d)
cp -r tests "$TEST_DIR"
for v in $PY_VERSIONS; do
    echo "=== Testing wheel on $v ==="
    "/opt/python/$v/bin/python" -m pip install -q --root-user-action=ignore "$WHEEL"
    (cd "$TEST_DIR" && "/opt/python/$v/bin/python" -m pytest -q tests)
done
rm -rf "$TEST_DIR"

mkdir -p dist
mv "$WHEEL" dist/
rm -rf "$RAW_DIR" "$REPAIRED_DIR"
