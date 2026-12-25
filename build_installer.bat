@echo off
setlocal

:: ============================================================
:: CoolSolve Windows Build + Installer Script
::
:: Requirements:
::   - Visual Studio 2022 with C++ Desktop Development workload
::   - Git (on PATH): CMake clones CoolProp and the model library
::   - Node.js (https://nodejs.org) for the React GUI frontend
::   - Python 3 (e.g. Anaconda) — needed by CoolProp's CMake scripts
::   - NSIS (https://nsis.sourceforge.net) for the installer
::
:: Update the paths in Section 1 if your installation differs.
::
:: Release build: the model library embedded in coolsolve.exe is the tag
:: (or branch) named by the LIBRARY_TAG environment variable, "main" by
:: default. A release embeds the tagged library, e.g.:
::   set "LIBRARY_TAG=v0.4"
::   build_installer.bat
:: ============================================================

:: --- Section 1: Configuration ---
:: Path to your Anaconda installation. Used to activate the conda env
:: below AND as one of the Python lookup locations. Harmless if absent.
set "ANACONDA_DIR=E:\Anaconda"
set "CONDA_ENV=fast_numpy_env"

:: CMake shipped with Visual Studio 2022 (Build Tools or Community). When it
:: is not there, the cmake found on PATH is used (checked in Section 2).
set "CMAKE_EXE=C:\Program Files (x86)\Microsoft Visual Studio\2022\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe"
if not exist "%CMAKE_EXE%" set "CMAKE_EXE=cmake"

:: Tag or branch of the model library to embed (see the header). It is always
:: passed to CMake: a build directory keeps the tag it cached, so a release
:: tag would otherwise stay in the cache of later development builds.
if not defined LIBRARY_TAG set "LIBRARY_TAG=main"

:: NSIS installer compiler.
set "MAKENSIS_EXE=C:\Program Files (x86)\NSIS\makensis.exe"
if not exist "%MAKENSIS_EXE%" set "MAKENSIS_EXE=C:\Program Files\NSIS\makensis.exe"

:: Override PYTHON_EXE to force a specific Python interpreter, e.g.:
::   set "PYTHON_EXE=C:\Anaconda3\python.exe"
:: Otherwise the script auto-discovers Python (see :find_python below).

:: Root of the project (directory containing this bat file)
set "PROJECT_DIR=%~dp0"
set "PROJECT_DIR=%PROJECT_DIR:~0,-1%"

:: --- Section 2: Environment setup (Anaconda PATH + Python discovery) ---
echo [1/5] Setting up environment...

:: Prepend Anaconda to PATH (no-op if ANACONDA_DIR does not exist).
set "PATH=%ANACONDA_DIR%;%ANACONDA_DIR%\Scripts;%ANACONDA_DIR%\Library\bin;%PATH%"

:: Activate the conda environment if Anaconda is installed (sets
:: CONDA_PREFIX etc.). Harmless if activate.bat is missing.
if exist "%ANACONDA_DIR%\Scripts\activate.bat" (
    call "%ANACONDA_DIR%\Scripts\activate.bat" %CONDA_ENV%
) else (
    echo WARNING: Anaconda not found at "%ANACONDA_DIR%" — relying on Python auto-discovery.
)

:: Git: FetchContent clones CoolProp and the model library at configure time.
where git >nul 2>&1
if errorlevel 1 (
    echo.
    echo ERROR: git was not found on PATH. CMake needs it to fetch CoolProp
    echo        and the model library. Install Git for Windows
    echo        ^(https://git-scm.com/download/win^) and re-run this script.
    echo.
    pause
    exit /b 1
)

:: CMake: the one of Visual Studio 2022 (Section 1) or, failing that, the one on PATH.
if /i "%CMAKE_EXE%"=="cmake" (
    where cmake >nul 2>&1
    if errorlevel 1 (
        echo.
        echo ERROR: cmake was not found: neither the Visual Studio 2022 one ^(see CMAKE_EXE
        echo        in Section 1^) nor one on PATH. Install CMake or the Visual Studio 2022
        echo        C++ Desktop Development workload, then re-run this script.
        echo.
        pause
        exit /b 1
    )
)

:: CoolProp's CMake calls find_package(Python) at configure time and
:: aborts if no interpreter is found. Resolve Python once here and pass
:: it explicitly via -DPython_EXECUTABLE so the build does not silently
:: depend on the right conda env being active.
call :find_python
if errorlevel 1 (
    echo.
    echo ERROR: Python interpreter not found. CoolProp's CMake scripts
    echo        require Python 3 at configure time.
    echo.
    echo        I tried, in order:
    echo          1. The PYTHON_EXE environment variable ^(full path override^)
    echo          2. "python" on PATH
    echo          3. "%ANACONDA_DIR%\envs\%CONDA_ENV%\python.exe"
    echo          4. "%ANACONDA_DIR%\python.exe"
    echo          5. Common Anaconda / Miniconda / Python.org install locations
    echo.
    echo        Fix: set the PYTHON_EXE environment variable to the full
    echo        path of your python.exe, then re-run this script. Example:
    echo.
    echo          set "PYTHON_EXE=C:\Anaconda3\python.exe"
    echo          build_installer.bat
    echo.
    echo        Or install Python 3 from https://www.python.org/downloads/
    echo        or Anaconda from https://www.anaconda.com/download/
    echo.
    pause
    exit /b 1
)
echo        Using Python: "%PYTHON_EXE%"
"%PYTHON_EXE%" --version

:: --- Section 3: Build the React GUI frontend ---
echo [2/5] Building React GUI frontend (npm run build)...
where node >nul 2>&1
if %ERRORLEVEL% neq 0 (
    echo WARNING: Node.js not found in PATH. Skipping GUI frontend build.
    echo          The server will launch in dev mode ^(GUI served from filesystem^).
    echo          To embed the GUI, install Node.js ^(https://nodejs.org^) and re-run.
    goto :skip_npm
)
cd "%PROJECT_DIR%\gui"
call npm ci
if %ERRORLEVEL% neq 0 (
    echo Error running npm ci.
    pause
    exit /b %ERRORLEVEL%
)
call npm run build
if %ERRORLEVEL% neq 0 (
    echo Error building the GUI frontend.
    pause
    exit /b %ERRORLEVEL%
)
:skip_npm

:: --- Section 4: Configure CMake ---
:: -DPython_EXECUTABLE makes FindPython use the interpreter resolved above,
:: independent of which conda env (if any) is currently active.
echo [3/5] Configuring CMake...
if not exist "%PROJECT_DIR%\build" mkdir "%PROJECT_DIR%\build"
cd "%PROJECT_DIR%\build"
echo        Model library: %LIBRARY_TAG%
:: The embedded library is about 50 MB of C++ arrays: the 32-bit MSVC host
:: compiler can run out of heap on it (C1060). Ask MSBuild for the 64-bit host
:: tools; unlike -T host=x64 this does not change the generator settings cached
:: in an existing build directory.
set "PreferredToolArchitecture=x64"
"%CMAKE_EXE%" "%PROJECT_DIR%" -G "Visual Studio 17 2022" -A x64 -DCOOLSOLVE_BUILD_GUI=ON -DCOOLSOLVE_BUILD_TESTS=OFF -DCOOLSOLVE_LIBRARY_TAG="%LIBRARY_TAG%" -DPython_EXECUTABLE="%PYTHON_EXE%"
if %ERRORLEVEL% neq 0 (
    echo Error during CMake configuration.
    pause
    exit /b %ERRORLEVEL%
)

:: --- Section 5: Compile ---
echo [4/5] Compiling CoolSolve with GUI (Release)...
"%CMAKE_EXE%" --build . --config Release --target coolsolve
if %ERRORLEVEL% neq 0 (
    echo Error during compilation.
    pause
    exit /b %ERRORLEVEL%
)

:: coolsolve.exe is installed alone: every DLL it needs must be part of Windows.
"%PYTHON_EXE%" "%PROJECT_DIR%\tools\check_windows_exe.py" "%PROJECT_DIR%\build\Release\coolsolve.exe"
if errorlevel 1 (
    echo Error: coolsolve.exe needs a DLL that the installer does not bring.
    pause
    exit /b 1
)

:: --- Section 6: Generate installer ---
echo [5/5] Generating Windows Installer...
cd "%PROJECT_DIR%"
if not exist "%MAKENSIS_EXE%" goto :no_nsis
"%MAKENSIS_EXE%" "%PROJECT_DIR%\coolsolve.nsi"
if errorlevel 1 (
    echo Error during installer generation.
    pause
    exit /b 1
)
:: The installer is named after the version in coolsolve.nsi (CoolSolve_v<VERSION>_Installer.exe).
set "INSTALLER_NAME="
for /f "delims=" %%F in ('dir /b /o-d "%PROJECT_DIR%\CoolSolve_v*_Installer.exe" 2^>nul') do if not defined INSTALLER_NAME set "INSTALLER_NAME=%%F"
echo.
echo SUCCESS! %INSTALLER_NAME% has been created in:
echo   %PROJECT_DIR%
goto :done

:no_nsis
echo.
echo WARNING: makensis.exe not found at "%MAKENSIS_EXE%"
echo Install NSIS from https://nsis.sourceforge.net and rerun,
echo or run manually:  makensis "%PROJECT_DIR%\coolsolve.nsi"

:done
pause
endlocal
exit /b 0


:: ============================================================
:: Subroutine: locate the Python interpreter.
:: Sets the PYTHON_EXE variable and returns 0 on success, 1 on failure.
:: Search order:
::   1. The PYTHON_EXE environment variable (user override, full path)
::   2. "python" on PATH (via "where python" — benefits from the PATH
::      prepend done in Section 2)
::   3. %ANACONDA_DIR%\envs\%CONDA_ENV%\python.exe  (the conda env)
::   4. %ANACONDA_DIR%\python.exe                    (Anaconda base)
::   5. Common Anaconda / Miniconda / Python.org install paths
:: ============================================================
:find_python

:: 1. User-provided override (must be a full path that exists).
if defined PYTHON_EXE if exist "%PYTHON_EXE%" exit /b 0

:: 2. "python" found on PATH (first match wins).
for /f "delims=" %%i in ('where python 2^>nul') do (
    set "PYTHON_EXE=%%i"
    exit /b 0
)

:: 3. The conda env named by CONDA_ENV under ANACONDA_DIR.
if exist "%ANACONDA_DIR%\envs\%CONDA_ENV%\python.exe" (
    set "PYTHON_EXE=%ANACONDA_DIR%\envs\%CONDA_ENV%\python.exe"
    exit /b 0
)

:: 4. Anaconda base environment.
if exist "%ANACONDA_DIR%\python.exe" (
    set "PYTHON_EXE=%ANACONDA_DIR%\python.exe"
    exit /b 0
)

:: 5. Common install locations for Anaconda, Miniconda, and python.org.
for %%P in (
    "C:\Anaconda\python.exe"
    "C:\Anaconda3\python.exe"
    "C:\ProgramData\Anaconda3\python.exe"
    "C:\ProgramData\miniconda3\python.exe"
    "%LOCALAPPDATA%\Programs\Python\Python313\python.exe"
    "%LOCALAPPDATA%\Programs\Python\Python312\python.exe"
    "%LOCALAPPDATA%\Programs\Python\Python311\python.exe"
    "%LOCALAPPDATA%\Programs\Python\Python310\python.exe"
    "%USERPROFILE%\Anaconda3\python.exe"
    "%USERPROFILE%\miniconda3\python.exe"
    "C:\Python313\python.exe"
    "C:\Python312\python.exe"
    "C:\Python311\python.exe"
    "C:\Python310\python.exe"
) do (
    if exist %%~P (
        set "PYTHON_EXE=%%~P"
        exit /b 0
    )
)

:: Not found anywhere.
exit /b 1
