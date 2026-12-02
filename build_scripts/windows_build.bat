@echo off
REM Builds the Windows wheel and tests it on all Python versions in VERSIONS.
REM Run from the repo root:  build_scripts\windows_build.bat
REM
REM The extension is built against the Python stable ABI (abi3), so a single wheel, built with
REM the first version in VERSIONS, works for all of them.
REM Note: the code generation test compiles C code, so MSVC Build Tools must be installed.
setlocal

REM Python versions (minor versions of Python 3). The wheel is built with the first one
REM and tested on all of them.
set VERSIONS=12 13 14 15
for /f "tokens=1" %%v in ("%VERSIONS%") do set BUILD_VERSION=%%v
set ROOT=%CD%

REM Create build venvs if necessary, and make sure build tools are installed
for %%v in (%VERSIONS%) do (
    if not exist "build_envs\env3%%v" (
        py -3.%%v -m venv build_envs\env3%%v || exit /b 1
    )
    "%ROOT%\build_envs\env3%%v\Scripts\python" -m pip install -q -U pip build pytest || exit /b 1
)

REM Build the wheel
echo === Building wheel with Python 3.%BUILD_VERSION% ===
set WHEEL_DIR=%TEMP%\fdt_wheel
if exist "%WHEEL_DIR%" rmdir /s /q "%WHEEL_DIR%"
"%ROOT%\build_envs\env3%BUILD_VERSION%\Scripts\python" -m build --wheel -o "%WHEEL_DIR%" || exit /b 1
for %%f in ("%WHEEL_DIR%\*.whl") do set WHEEL=%%f

REM Test the wheel on all Python versions (run from a temp dir so the installed wheel,
REM not the source tree, is tested)
set TEST_DIR=%TEMP%\fdt_test
if exist "%TEST_DIR%" rmdir /s /q "%TEST_DIR%"
xcopy /e /i /q tests "%TEST_DIR%\tests" > nul || exit /b 1
for %%v in (%VERSIONS%) do (
    echo === Testing wheel on Python 3.%%v ===
    "%ROOT%\build_envs\env3%%v\Scripts\python" -m pip install -q "%WHEEL%" || exit /b 1
    "%ROOT%\build_envs\env3%%v\Scripts\python" -m pip install -q --force-reinstall --no-deps "%WHEEL%" || exit /b 1
    pushd "%TEST_DIR%"
    "%ROOT%\build_envs\env3%%v\Scripts\python" -m pytest -q tests
    if errorlevel 1 (
        popd
        exit /b 1
    )
    popd
)
rmdir /s /q "%TEST_DIR%"

if not exist dist mkdir dist
move /y "%WHEEL%" dist\ > nul || exit /b 1
rmdir /s /q "%WHEEL_DIR%"

REM Cleanup
REM rmdir /s /q build_envs

endlocal
