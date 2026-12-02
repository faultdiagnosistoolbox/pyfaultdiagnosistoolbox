# Build instructions

Make sure version number is correct in `pyproject.toml`, `src/faultdiagnosistoolbox/_version.py` and `docs/conf.py` before building.

## Build wheels
Binaries shall be compiled for platforms MacOS, Windows, Linux-arm and Linux x86 and support the 4 latest Python
releases.

The extension module is built against the Python stable ABI (`abi3`, see `STABLE_ABI` in `CMakeLists.txt` and
`wheel.py-api` in `pyproject.toml`). Therefore only **one wheel per platform** is built, tagged `cp312-abi3`, which
works for Python 3.12 and all later versions. Each build script builds the wheel with the oldest supported Python
version, and then installs and tests it (`pytest tests`) on all supported versions. When a new Python version is
released, just add it to the version list in the build scripts so it is tested.

### Linux ARM and x86
Built on a MacOS host using Docker, based on the official `manylinux_2_28` images. A single Dockerfile,
`Docker/Dockerfile_linux`, is used for both architectures; the base image is selected with the `BASE_IMAGE` build
argument.
1. To change which Python versions are used, update `PY_VERSIONS` in `Docker/Dockerfile_linux` (interpreter names as
   found in `/opt/python` in the manylinux image, e.g. `cp315-cp315`). The first one is used to build the wheel.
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
    Each container runs `build_scripts/linux_build.sh`, which builds the wheel, repairs it with `auditwheel`, tests it
    on each Python version in `PY_VERSIONS`, and places the resulting `manylinux` wheel in `dist/`. The x86 image runs under
    emulation on an ARM Mac and is therefore slower.

    For debugging, start an interactive shell in the container instead:
    ```bash
    docker run --rm -it -v `pwd`:/fdt_build build_fdt_arm /bin/bash
    ```

### MacOS
1. To change which Python versions are used, update `VERSIONS` in `build_scripts/macos_build.sh` (requires
   `python3.XX` executables on the path).
1. Run the build script by running
    ```bash
    ./build_scripts/macos_build.sh
    ```
    This builds the wheel (targeting macOS 11.0 and later), tests it on all versions in `VERSIONS`, and also builds the
    source distribution (sdist). The sdist is built
    from the committed files (`git archive HEAD`), so commit all changes before building.

### Windows
Built on a separate Windows machine with the Python versions installed (from python.org, so that the `py` launcher
is available) and MSVC Build Tools (needed both to build the extension and by the code generation test).
1. To change which Python versions are used, update `VERSIONS` in `build_scripts\windows_build.bat`.
1. Run, from the repo root,
    ```bat
    build_scripts\windows_build.bat
    ```
    This builds the wheel, tests it on all versions in `VERSIONS`, and places it in `dist\`.

### Send to pypi


## Build documentation
The documentation is built using Sphinx using the command
```bash
sphinx-build -M html docs doc_build
```
and build dependencies can be found in `docs/requirements-doc.txt`.

## Build development environment
Create a venv and install dependencies defined in `requirements-develop.txt` (includes `scikit-build-core` and
`nanobind`, needed to build the extension inside the venv). Then install the toolbox as an editable package:
```bash
pip install -r requirements-develop.txt
pip install --no-build-isolation -e .
```
Python code is used directly from `src/`. The C++ extension is built in a persistent build directory,
`build/<wheel tag>/` (configured in `[[tool.scikit-build.overrides]]` in `pyproject.toml`, editable installs
only), and is **rebuilt automatically when the package is imported** after a change to the C++ code. The build
output is printed on import; set `SKBUILD_EDITABLE_SKIP=1` to skip the rebuild check.

Re-run `pip install --no-build-isolation -e .` if `CMakeLists.txt` or `pyproject.toml` change, or after
switching Python version. `--no-build-isolation` is required for the automatic rebuild to work.

## Run test suite
With a development environment active, run the test-suite using `pytest` by running
```bash
python -m pytest -v --cov=faultdiagnosistoolbox
```
or
```bash
python -m pytest -v --cov=faultdiagnosistoolbox --cov-report=html
````
