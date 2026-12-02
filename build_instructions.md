# Build instructions

Make sure version number is correct in `pyproject.toml`, `src/faultdiagnosistoolbox/_version.py` and `docs/conf.py` before building.

## Build wheels
Binaries for the 4 latest Python releases shall be compiled for platforms MacOS, Windows, Linux-arm and Linux x86.

### Linux ARM and x86
Built on a MacOS host using Docker, based on the official `manylinux_2_28` images. A single Dockerfile,
`Docker/Dockerfile_linux`, is used for both architectures; the base image is selected with the `BASE_IMAGE` build
argument.
1. To change which Python versions are built, update `PY_VERSIONS` in `Docker/Dockerfile_linux` (interpreter names as
   found in `/opt/python` in the manylinux image, e.g. `cp315-cp315`).
1. Create (or re-create, to pick up new Python patch releases) the docker images for ARM and x86 by running, from the
   repo root,
    ```bash
    docker build --pull --tag build_fdt_arm -f Docker/Dockerfile_linux \
      --build-arg BASE_IMAGE=quay.io/pypa/manylinux_2_28_aarch64:latest Docker
    docker build --pull --tag build_fdt_x86 --platform=linux/amd64 -f Docker/Dockerfile_linux \
      --build-arg BASE_IMAGE=quay.io/pypa/manylinux_2_28_x86_64:latest Docker
    ```
1. Build the wheels by running, from the repo root,
    ```bash
    docker run --rm -v `pwd`:/fdt_build build_fdt_arm
    docker run --rm --platform=linux/amd64 -v `pwd`:/fdt_build build_fdt_x86
    ```
    Each container runs `build_scripts/linux_build.sh`, which builds a wheel for each Python version in `PY_VERSIONS`,
    repairs it with `auditwheel`, and places the resulting `manylinux` wheels in `dist/`. The x86 image runs under
    emulation on an ARM Mac and is therefore slower.

    For debugging, start an interactive shell in the container instead:
    ```bash
    docker run --rm -it -v `pwd`:/fdt_build build_fdt_arm /bin/bash
    ```

### MacOS
1. Update `build_scripts/macos_build.sh`.
1. Run the build script by running
    ```bash
    ./build_scripts/macos_build.sh
    ```
    This builds wheels (targeting macOS 11.0 and later) and also the source distribution (sdist). The sdist is built
    from the committed files (`git archive HEAD`), so commit all changes before building.

### Windows


### Send to pypi


## Build documentation
The documentation is built using Sphinx using the command
```bash
sphinx-build -M html docs doc_build
```
and build dependencies can be found in `docs/requirements-doc.txt`.

## Build development environment
Create a venv and install dependencies defined in `requirements-develop.txt`. Install the toolbox as editable package by running
```bash
pip install -e .
```

## Run test suite
With a development environment active, run the test-suite using `pytest` by running
```bash
python -m pytest -v --cov=faultdiagnosistoolbox
```
or
```bash
python -m pytest -v --cov=faultdiagnosistoolbox --cov-report=html
````
