#!/bin/sh
# Builds manylinux wheels inside the Docker image from Docker/Dockerfile_linux.
# Build the images (see header of Docker/Dockerfile_linux), then from the repo root:
#   docker run --rm -v `pwd`:/fdt_build build_fdt_arm
#   docker run --rm --platform=linux/amd64 -v `pwd`:/fdt_build build_fdt_x86
set -e

RAW_DIR=/tmp/raw_wheels
PY_VERSIONS=${PY_VERSIONS:-"cp312-cp312 cp313-cp313 cp314-cp314 cp315-cp315"}

for v in $PY_VERSIONS; do
    echo "=== Building wheel for $v ==="
    rm -rf "$RAW_DIR"
    "/opt/python/$v/bin/python" -m build --wheel -o "$RAW_DIR"
    auditwheel repair "$RAW_DIR"/*.whl -w dist
done

rm -rf "$RAW_DIR"
