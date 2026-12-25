# test_clean_windows.ps1 -- install CoolSolve on a Windows that has nothing else, and run the smoke test on it.
#
# Run by the job windows-clean of .github/workflows/packages.yml in a Windows container, where C:\src is the repository
# (with the installer in C:\src\package) and C:\git is Git for Windows (bash and curl for tools/smoke_test.sh).

$ErrorActionPreference = 'Stop'

# With the Visual C++ runtime on this Windows, the test would prove nothing.
foreach ($dll in 'msvcp140.dll', 'vcruntime140.dll', 'vcruntime140_1.dll') {
    if (Test-Path "$env:SystemRoot\System32\$dll") { Write-Host "FAIL: this Windows already has $dll"; exit 1 }
}

$installer = @(Get-ChildItem C:\src\package\CoolSolve_v*_Installer.exe)
if ($installer.Count -ne 1) { Write-Host "FAIL: $($installer.Count) installers in C:\src\package"; exit 1 }
Write-Host "Installing $($installer[0].Name)"
$setup = Start-Process $installer[0].FullName -ArgumentList '/S' -Wait -PassThru
$exe = "$env:ProgramFiles\CoolSolve\coolsolve.exe"
if ($setup.ExitCode -ne 0 -or -not (Test-Path $exe)) { Write-Host "FAIL: the installer returned $($setup.ExitCode)"; exit 1 }

# A missing DLL gives exit code -1073741515 (0xC0000135) without any message.
& $exe --version
if ($LASTEXITCODE -ne 0) { Write-Host "FAIL: coolsolve.exe does not start (exit code $LASTEXITCODE)"; exit 1 }

& C:\git\bin\bash.exe /c/src/tools/smoke_test.sh "/c/Program Files/CoolSolve/coolsolve.exe"
exit $LASTEXITCODE
