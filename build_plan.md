# Wheel builds: review of current process + CI automation proposal

## Progress checklist

Quick wins (current manual process)
- [x] macOS: set `MACOSX_DEPLOYMENT_TARGET=11.0` in `build_scripts/macos_build.sh` (verified: `macosx_11_0_arm64` tag)
- [x] Verify stray `src/faultdiagnosistoolbox/*.so` files don't leak into wheels (verified: only the built binary is included)
- [x] Temporarily drop 3.14t/3.15t builds (removed from `linux_build.sh` and both Dockerfiles)
- [ ] Re-add free-threaded builds (3.14t/3.15t) on all platforms, with `FREE_THREADED` in `nanobind_add_module`
  (abi3 does not cover free-threaded Python: these need per-version wheels built in addition to the abi3 wheel)
- [x] Linux: replace copy-pasted blocks + grep/sed wheel-name scraping with a loop and `build -o` / `auditwheel repair -w`
- [x] Linux: drop per-version venvs in Dockerfiles, merge the two Dockerfiles via a base-image `ARG` (`Docker/Dockerfile_linux`)
- [x] Linux: test-run the new Docker image + script (aarch64 + x86_64 wheels for cp312–cp315 built; cp315 aarch64 and cp312 x86_64 wheels pass all 50 tests in a clean container)
- [x] Tests: `watertank_test.py::test_codegen` assumes cwd is the repo root (cleanup does `os.listdir("src")`) and calls a bare `python` — use `sys.executable` and a tmp dir so tests can run against installed wheels (needed for cibuildwheel `test-command`)
- [x] Publish an sdist alongside the wheels (built in `macos_build.sh` from `git archive HEAD`; `sdist.exclude` in `pyproject.toml`; verified 92 KB, installs and passes tests)
- [ ] (Optional, on hold) Add musllinux wheels. Tried: wheels build fine, but useless in practice since
  `scikit-learn` has no musllinux wheels (and source build fails), and the package imports it at top level
  (`__init__.py` → `testselection_rf`). On aarch64 `matplotlib` also lacks musllinux wheels. Revisit if
  scikit-learn becomes an optional extra with lazy import.
- [ ] (Optional, on hold — not prioritized) Derive version from git tags (setuptools-scm metadata provider)

Stable ABI (optional, high value)
- [x] Port `get_cs_matrix`/`init_numpy` in `dmpermlib.cc` from NumPy C API to `nb::ndarray`; numpy no longer a
  build dependency. Also fixed memory leak in `dmperm()` (~1 KB/call: `csd` result and input arrays were never
  freed). Results identical to 0.12.6 on 37 random matrices; no performance penalty (`dmperm` slightly faster).
- [x] Enable `STABLE_ABI` in CMake + `wheel.py-api = "cp312"` → one `cp312-abi3` wheel per platform
  (`abi3audit --strict` clean)
- [x] Build scripts: build once with oldest Python, test the wheel on 3.12–3.15 (verified macOS, Linux aarch64/x86_64)
- [ ] Windows: test-run the updated `windows_build.bat` (not yet run)

CI automation
- [ ] Add `[tool.cibuildwheel]` config to `pyproject.toml`
- [ ] Add `.github/workflows/wheels.yml` (Linux x86_64/aarch64, macOS arm64, Windows; sdist job)
- [ ] Run via `workflow_dispatch` and compare artifacts with manually built wheels
- [ ] Set up PyPI Trusted Publishing + GitHub `pypi` environment
- [ ] TestPyPI dry-run, then first real release from CI
- [ ] (Optional) Separate fast `tests.yml` for PRs
- [ ] Clean up: remove `pypi_upload` target and token files; decide fate of `build_scripts/` and `Docker/`

## Context
Wheels for `faultdiagnosistoolbox` (one nanobind extension, `dmpermlib`, plus bundled CSparse, no external
shared libs) are built by hand on three machines: macOS (arm64) via `build_scripts/macos_build.sh`, Linux
(x86_64 + aarch64, manylinux_2_28) via Docker on the Mac + `build_scripts/linux_build.sh`, and Windows via
`build_scripts/windows_build.bat`. Upload is manual (`make pypi_upload`, twine + token file). No `.github/`
directory exists yet. Goal: comment on per-platform improvements and propose moving the whole thing to
GitHub Actions.

## Findings per platform

### macOS (`macos_build.sh`)
- **No `MACOSX_DEPLOYMENT_TARGET`** → the wheel is tagged with the build machine's OS version (e.g.
  `macosx_26_0_arm64`), so pip on any older macOS refuses it and falls back to sdist (or fails). Set it
  explicitly (e.g. `11.0`; raise only if C++20 library features force it).
- No 3.14t/3.15t builds, although Linux has them — inconsistent platform coverage.
- No x86_64 macOS (fine to drop; if wanted, CI can build it on `macos-15-intel` or as `universal2`).
- Built wheels aren't tested before upload.

### Linux (Docker + `linux_build.sh`)
- Six copy-pasted blocks; wheel name scraped from `build` output with grep/sed (fragile). Simpler:
  `python -m build --wheel -o /tmp/raw && auditwheel repair /tmp/raw/*.whl -w dist`, in a loop.
- The per-version venvs in the Dockerfiles are unnecessary — the manylinux image's `/opt/python/*/bin/python`
  can run `build` directly. The two Dockerfiles are identical except the base image (one `ARG` would do).
- `:latest` base + image built once → toolchain/Pythons frozen at whatever date you built the image; 3.15
  patch releases won't be picked up unless you rebuild.
- x86_64 runs under emulation on an ARM Mac (slow).
- This is essentially a hand-rolled `cibuildwheel` — which is the strongest argument for switching.
- musllinux (Alpine) wheels not built; cheap to add if desired.

### Windows (`windows_build.bat`)
- Reasonable, but needs a separate machine; no tests; no 3.14t/3.15t; no ARM64 (optional).

### Cross-cutting
- **Free-threaded builds**: `CMakeLists.txt` calls `nanobind_add_module(dmpermlib ...)` without
  `FREE_THREADED`, so the 3.14t/3.15t wheels make the interpreter re-enable the GIL on import (with a warning).
  Add `FREE_THREADED` (after checking the extension has no shared mutable state) or drop the t-builds.
- **Stable ABI opportunity**: `dmpermlib.cc` uses the raw NumPy C API (`import_array`, `PyArray_Check`,
  `PyArray_DATA`, `PyArray_TYPE` in `get_cs_matrix`). Replacing those with `nb::ndarray<const int32_t,
  nb::ndim<1>>` casts would (a) drop numpy as a build dependency and (b) allow `nanobind_add_module(... STABLE_ABI)`
  + `wheel.py-api = "cp312"` in `[tool.scikit-build]` → **one `cp312-abi3` wheel per platform covering
  3.12, 3.13, 3.14, 3.15 and future versions**. Only free-threaded builds still need per-version wheels.
  This removes the "rebuild every October" chore. Optional but high value.
- **No sdist** is published — add one (`python -m build --sdist`) so unsupported platforms can still build.
- **Stray binaries**: `src/faultdiagnosistoolbox/dmpermlib.cpython-*.so` are git-ignored but sit in the package
  dir; verify with `unzip -l` that they don't leak into wheels (add `wheel.exclude = ["**/*.so"]`-style guard
  if needed — scikit-build-core installs the freshly built one via CMake `install`).
- Upload uses a token file → replace with PyPI **Trusted Publishing** (OIDC, no secrets).
- Version is hard-coded (`0.12.7.dev`); optional: derive from git tags via scikit-build-core's
  `setuptools-scm` metadata provider so a tag == a release.

## Proposed CI setup (recommended approach: cibuildwheel on GitHub Actions)

### 1. `pyproject.toml` – add cibuildwheel config
```toml
[tool.cibuildwheel]
build = "cp312-* cp313-* cp314-* cp314t-* cp315-* cp315t-*"   # or "cp312-* cp314t-* cp315t-*" if abi3
skip = "*-musllinux_*"            # remove to also ship musllinux
test-requires = ["pytest"]
test-command = "pytest {project}/tests -q"
build-verbosity = 1

[tool.cibuildwheel.macos]
archs = ["arm64"]
environment = { MACOSX_DEPLOYMENT_TARGET = "11.0" }

[tool.cibuildwheel.linux]
manylinux-x86_64-image = "manylinux_2_28"
manylinux-aarch64-image = "manylinux_2_28"
```
(Check the cibuildwheel version's handling of free-threaded/pre-release identifiers; pin the action version.)

### 2. `.github/workflows/wheels.yml`
- Triggers: `pull_request`, `push` to master, `workflow_dispatch`, and `release: published`.
- `build_wheels` matrix (native runners, all free for public repos):
  `ubuntu-latest` (x86_64), `ubuntu-24.04-arm` (aarch64), `macos-14`/`macos-15` (arm64), `windows-latest`
  (+ optionally `windows-11-arm`, `macos-15-intel`). Step: `pypa/cibuildwheel@<pinned>`, upload
  `wheelhouse/*.whl` with `actions/upload-artifact` (unique name per OS).
- `build_sdist`: `pipx run build --sdist`, upload artifact.
- `publish` (only on `release: published`): `needs` both jobs, download artifacts merged into `dist/`,
  `pypa/gh-action-pypi-publish@release/v1`, `permissions: id-token: write`, GitHub `environment: pypi`
  (add required reviewer for a manual approval gate). Optional parallel job → TestPyPI on `workflow_dispatch`.

### 3. Optional `.github/workflows/tests.yml`
Fast `pip install . && pytest` on PRs across a small OS × Python matrix (or rely on cibuildwheel's test-command).

### 4. One-time manual steps (user)
- On pypi.org: project → Publishing → add trusted publisher (owner `faultdiagnosistoolbox`, repo
  `pyfaultdiagnosistoolbox`, workflow `wheels.yml`, environment `pypi`).
- In GitHub repo settings: create environment `pypi`.

### 5. Clean-up after CI is proven
Keep `build_scripts/` + `Docker/` for local debugging (or replace with `pipx run cibuildwheel --platform linux`
locally, which uses Docker the same way), remove `pypi_upload` target and token files.

## Suggested order
1. Add `FREE_THREADED` decision + `MACOSX_DEPLOYMENT_TARGET` (quick wins, also for current manual process).
2. Add cibuildwheel config + workflow; run via `workflow_dispatch`, compare artifacts with current wheels.
3. Set up trusted publishing; do a TestPyPI dry-run, then a real release.
4. (Optional) Port `get_cs_matrix` to `nb::ndarray` → stable ABI → shrink matrix.

## Critical files
- `pyproject.toml` (cibuildwheel + scikit-build config)
- `CMakeLists.txt` (`nanobind_add_module` flags: `FREE_THREADED`, optionally `STABLE_ABI`)
- `src/src_extension/dmpermlib.cc` (`init_numpy`, `get_cs_matrix` – only if going abi3)
- new: `.github/workflows/wheels.yml`

## Verification
- Locally: `pipx run cibuildwheel --platform linux --archs aarch64` on the Mac reproduces the Linux CI job.
- In CI: `workflow_dispatch` run → all matrix jobs green (cibuildwheel runs `pytest tests` against each
  installed wheel), inspect artifact names/tags (`macosx_11_0_arm64`, `manylinux_2_28_*`, `win_amd64`).
- `unzip -l` a wheel to confirm a single `dmpermlib` binary.
- For 3.14t: `python -X gil=0 -c "import faultdiagnosistoolbox"` emits no GIL-re-enabled warning.
- Publish first to TestPyPI, `pip install -i https://test.pypi.org/simple/ faultdiagnosistoolbox` on each OS.
