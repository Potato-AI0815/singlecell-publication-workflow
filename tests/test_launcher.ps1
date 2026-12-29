<#
.SYNOPSIS
    Offline regression tests for scripts/run_one_click.ps1 (Windows PowerShell 5.1).

.DESCRIPTION
    Exercises the launcher CLI against a synthetic fake "Rscript" (.cmd) inside an
    independent temporary directory. No real R, no real data, no network access.

    Covered scenarios:
      pass_clean       - clean success, FINAL_STATUS=PASS
      stderr_success   - R writes warnings to stderr ("There were 50 or more
                         warnings") but succeeds with PASS_WITH_WARNINGS; the
                         launcher must still exit 0 and keep stderr as diagnostics
      r_fail_7         - R exits 7 after writing an error to stderr; the launcher
                         must return exit code 7 verbatim
      r_fail_7_silent  - R exits 7 with no stderr output; isolates the
                         Write-Error-under-Stop exit code swallow
      stderr_no_marker - R warns on stderr, exits 0, but emits no RUN_COMPLETE;
                         launcher must exit 20 (not 1)
      no_run_complete  - R exits 0 without RUN_COMPLETE; launcher must exit 20
      no_qa_file       - RUN_COMPLETE emitted but FINAL_STATUS.txt missing; exit 21
      qa_fail          - FINAL_STATUS.txt contains FAIL; launcher must exit 22
      dep_fail         - dependency check exits 5; launcher must return 5 verbatim
      dep_warn_ok      - dependency check warns on stderr but exits 0; run proceeds

    All paths intentionally contain spaces. The fake Rscript is a .cmd so it runs
    as a separate CLI process with real exit codes. Temporary files are created
    only inside this script's own verified temp directory, which is removed at
    the end after a safety check.

.PARAMETER LauncherPath
    Launcher script under test. Defaults to <repo>\scripts\run_one_click.ps1.

.EXAMPLE
    powershell.exe -NoProfile -ExecutionPolicy Bypass -File tests\test_launcher.ps1

.EXAMPLE
    powershell.exe -NoProfile -ExecutionPolicy Bypass -File tests\test_launcher.ps1 -LauncherPath .\copy_of_launcher.ps1
#>
[CmdletBinding()]
param(
  [string]$LauncherPath
)

$ErrorActionPreference = 'Continue' # harness must tolerate child process stderr noise
$script:Passed = 0
$script:Failed = 0

if (-not $LauncherPath) {
  # $PSScriptRoot is not reliable inside param defaults on Windows PowerShell 5.1,
  # so the default launcher path is resolved here in the script body.
  $LauncherPath = Join-Path (Split-Path -Parent $PSScriptRoot) 'scripts\run_one_click.ps1'
}

function Write-Check {
  param([bool]$Condition, [string]$Name, [string]$Detail)
  if ($Condition) {
    $script:Passed++
    Write-Host "PASS  $Name"
  } else {
    $script:Failed++
    Write-Host "FAIL  $Name"
    if ($Detail) { Write-Host "      $Detail" }
  }
}

# Write-Error output is hard-wrapped at the console width (mid-word) when the
# child process is redirected, so strip line breaks before substring matching.
function ConvertTo-MatchText {
  param([string]$Text)
  if ($null -eq $Text) { return '' }
  return ($Text -replace "`r`n", '' -replace "`n", '' -replace "`r", '')
}

function Invoke-CapturedProcess {
  param([string]$FileName, [string]$Arguments)
  $psi = New-Object System.Diagnostics.ProcessStartInfo
  $psi.FileName = $FileName
  $psi.Arguments = $Arguments
  $psi.UseShellExecute = $false
  $psi.RedirectStandardOutput = $true
  $psi.RedirectStandardError = $true
  $psi.CreateNoWindow = $true
  $psi.StandardOutputEncoding = [System.Text.Encoding]::Default
  $psi.StandardErrorEncoding = [System.Text.Encoding]::Default
  $proc = New-Object System.Diagnostics.Process
  $proc.StartInfo = $psi
  if (-not $proc.Start()) { throw "Failed to start process: $FileName" }
  $stdoutTask = $proc.StandardOutput.ReadToEndAsync()
  $stderrTask = $proc.StandardError.ReadToEndAsync()
  $proc.WaitForExit()
  return [pscustomobject]@{
    ExitCode = $proc.ExitCode
    Stdout   = $stdoutTask.Result
    Stderr   = $stderrTask.Result
  }
}

$launcherFull = [System.IO.Path]::GetFullPath($LauncherPath)
if (-not (Test-Path -LiteralPath $launcherFull -PathType Leaf)) {
  throw "Launcher not found: $launcherFull"
}
if (-not $env:TEMP) { throw 'TEMP environment variable is not set.' }

# Independent temp root; the name contains spaces on purpose.
$tempBase = [System.IO.Path]::GetFullPath($env:TEMP).TrimEnd('\')
$testRoot = Join-Path $tempBase ('launcher test ' + [guid]::NewGuid().ToString('N').Substring(0, 8))
if ($testRoot -match '[&|<>^%"!()]') {
  throw "Temp path contains cmd-special characters, refusing to run: $testRoot"
}
if (Test-Path -LiteralPath $testRoot) {
  throw "Temp root already exists (guid collision): $testRoot"
}

$fakeSkillRoot = Join-Path $testRoot 'fake skill'
$fakeScriptsDir = Join-Path $fakeSkillRoot 'scripts'
$fakeBinDir = Join-Path $testRoot 'fake bin'
$workDir = Join-Path $testRoot 'work dir'
$launcherCopy = Join-Path $fakeScriptsDir 'run_one_click.ps1'
$fakeRscript = Join-Path $fakeBinDir 'fake Rscript.cmd'
$configPath = Join-Path $workDir 'config file.yml'
$psExe = Join-Path $PSHome 'powershell.exe'

# Fake Rscript (.cmd). Branches on FAKE_R_SCENARIO / FAKE_R_RESULT_ROOT env vars.
# Distinguishes the dependency-check call from the main run by the script name
# passed as first argument. Writes CRLF line endings, ASCII only.
$fakeCmdLines = @(
  '@echo off',
  'setlocal',
  'rem Fake Rscript stand-in generated by tests/test_launcher.ps1. Not real R; synthetic data only.',
  'if "%~1"=="" exit /b 90',
  'if /i "%~n1"=="install_dependencies" goto depcheck',
  'goto mainrun',
  '',
  ':depcheck',
  'if /i "%FAKE_R_SCENARIO%"=="dep_fail" goto dep_fail',
  'if /i "%FAKE_R_SCENARIO%"=="dep_warn_ok" goto dep_warn_ok',
  'echo [fake-R] dependency check ok',
  'exit /b 0',
  '',
  ':dep_fail',
  'echo [fake-R] dependency check running',
  'echo [fake-R] dependency check warning 1>&2',
  'exit /b 5',
  '',
  ':dep_warn_ok',
  'echo [fake-R] dependency check ok',
  'echo [fake-R] dependency warning: many warnings 1>&2',
  'exit /b 0',
  '',
  ':mainrun',
  'if /i "%FAKE_R_SCENARIO%"=="pass_clean" goto scen_pass_clean',
  'if /i "%FAKE_R_SCENARIO%"=="stderr_success" goto scen_stderr_success',
  'if /i "%FAKE_R_SCENARIO%"=="dep_warn_ok" goto scen_pass_clean',
  'if /i "%FAKE_R_SCENARIO%"=="r_fail_7" goto scen_r_fail_7',
  'if /i "%FAKE_R_SCENARIO%"=="r_fail_7_silent" goto scen_r_fail_7_silent',
  'if /i "%FAKE_R_SCENARIO%"=="stderr_no_marker" goto scen_stderr_no_marker',
  'if /i "%FAKE_R_SCENARIO%"=="no_run_complete" goto scen_no_run_complete',
  'if /i "%FAKE_R_SCENARIO%"=="no_qa_file" goto scen_no_qa_file',
  'if /i "%FAKE_R_SCENARIO%"=="qa_fail" goto scen_qa_fail',
  'echo [fake-R] unknown scenario [%FAKE_R_SCENARIO%] 1>&2',
  'exit /b 91',
  '',
  ':scen_pass_clean',
  'echo [fake-R] stage 01 preflight ok',
  'echo [fake-R] stage 13 final qa ok',
  'if not exist "%FAKE_R_RESULT_ROOT%\14_qa" mkdir "%FAKE_R_RESULT_ROOT%\14_qa"',
  'echo PASS>"%FAKE_R_RESULT_ROOT%\14_qa\FINAL_STATUS.txt"',
  'echo RUN_COMPLETE=%FAKE_R_RESULT_ROOT%',
  'exit /b 0',
  '',
  ':scen_stderr_success',
  'echo [fake-R] stage 01 preflight ok',
  'echo [fake-R] stage 13 final qa ok',
  'echo [fake-R] warning line one 1>&2',
  'echo There were 50 or more warnings use warnings to see the first 50 1>&2',
  'if not exist "%FAKE_R_RESULT_ROOT%\14_qa" mkdir "%FAKE_R_RESULT_ROOT%\14_qa"',
  'echo PASS_WITH_WARNINGS>"%FAKE_R_RESULT_ROOT%\14_qa\FINAL_STATUS.txt"',
  'echo RUN_COMPLETE=%FAKE_R_RESULT_ROOT%',
  'exit /b 0',
  '',
  ':scen_r_fail_7',
  'echo [fake-R] stage 01 preflight ok',
  'echo [fake-R] Error: model fitting failed 1>&2',
  'exit /b 7',
  '',
  ':scen_r_fail_7_silent',
  'echo [fake-R] stage 01 preflight ok',
  'exit /b 7',
  '',
  ':scen_stderr_no_marker',
  'echo [fake-R] stage 01 preflight ok',
  'echo [fake-R] warning line one 1>&2',
  'echo There were 50 or more warnings use warnings to see the first 50 1>&2',
  'exit /b 0',
  '',
  ':scen_no_run_complete',
  'echo [fake-R] stage 01 preflight ok',
  'echo [fake-R] finished without emitting marker',
  'exit /b 0',
  '',
  ':scen_no_qa_file',
  'echo [fake-R] stage 01 preflight ok',
  'echo RUN_COMPLETE=%FAKE_R_RESULT_ROOT%',
  'exit /b 0',
  '',
  ':scen_qa_fail',
  'echo [fake-R] stage 01 preflight ok',
  'if not exist "%FAKE_R_RESULT_ROOT%\14_qa" mkdir "%FAKE_R_RESULT_ROOT%\14_qa"',
  'echo FAIL>"%FAKE_R_RESULT_ROOT%\14_qa\FINAL_STATUS.txt"',
  'echo RUN_COMPLETE=%FAKE_R_RESULT_ROOT%',
  'exit /b 0'
)

$scenarios = @(
  @{ Name = 'pass_clean';      Scenario = 'pass_clean';      SkipDep = $true;  ExpectCode = 0
     ExpectStdout = @('RUN_COMPLETE=', 'FINAL_STATUS=PASS'); ExpectStderr = @() },
  @{ Name = 'stderr_success';  Scenario = 'stderr_success';  SkipDep = $true;  ExpectCode = 0
     ExpectStdout = @('RUN_COMPLETE=', 'FINAL_STATUS=PASS_WITH_WARNINGS')
     ExpectStderr = @('50 or more warnings') },
  @{ Name = 'r_fail_7';        Scenario = 'r_fail_7';        SkipDep = $true;  ExpectCode = 7
     ExpectStdout = @(); ExpectStderr = @('Workflow failed with R exit code 7') },
  @{ Name = 'r_fail_7_silent'; Scenario = 'r_fail_7_silent'; SkipDep = $true;  ExpectCode = 7
     ExpectStdout = @(); ExpectStderr = @('Workflow failed with R exit code 7') },
  @{ Name = 'stderr_no_marker'; Scenario = 'stderr_no_marker'; SkipDep = $true; ExpectCode = 20
     ExpectStdout = @(); ExpectStderr = @('50 or more warnings', 'RUN_COMPLETE') },
  @{ Name = 'no_run_complete'; Scenario = 'no_run_complete'; SkipDep = $true;  ExpectCode = 20
     ExpectStdout = @(); ExpectStderr = @('RUN_COMPLETE') },
  @{ Name = 'no_qa_file';      Scenario = 'no_qa_file';      SkipDep = $true;  ExpectCode = 21
     ExpectStdout = @('RUN_COMPLETE='); ExpectStderr = @('status file is missing') },
  @{ Name = 'qa_fail';         Scenario = 'qa_fail';         SkipDep = $true;  ExpectCode = 22
     ExpectStdout = @('RUN_COMPLETE='); ExpectStderr = @('did not pass') },
  @{ Name = 'dep_fail';        Scenario = 'dep_fail';        SkipDep = $false; ExpectCode = 5
     ExpectStdout = @('dependency check'); ExpectStderr = @() },
  @{ Name = 'dep_warn_ok';     Scenario = 'dep_warn_ok';     SkipDep = $false; ExpectCode = 0
     ExpectStdout = @('FINAL_STATUS=PASS'); ExpectStderr = @('dependency warning') }
)

Write-Host "Launcher under test: $launcherFull"
Write-Host "Temp root:           $testRoot"
Write-Host "PowerShell:          $($PSVersionTable.PSVersion)"
Write-Host ""

try {
  New-Item -ItemType Directory -Force -Path $fakeScriptsDir, $fakeBinDir, $workDir | Out-Null
  Copy-Item -LiteralPath $launcherFull -Destination $launcherCopy -Force
  # Synthetic entries only; the fake Rscript never executes them.
  Set-Content -LiteralPath (Join-Path $fakeSkillRoot 'run_all.R') -Value '# synthetic placeholder; fake Rscript ignores this file' -Encoding ASCII
  Set-Content -LiteralPath (Join-Path $fakeSkillRoot 'install_dependencies.R') -Value '# synthetic placeholder; fake Rscript ignores this file' -Encoding ASCII
  Set-Content -LiteralPath $configPath -Value 'analysis: {mode: full} # synthetic config for launcher tests' -Encoding ASCII
  [System.IO.File]::WriteAllText($fakeRscript, ($fakeCmdLines -join "`r`n") + "`r`n", [System.Text.Encoding]::ASCII)

  foreach ($sc in $scenarios) {
    $resultRoot = Join-Path $workDir ('result root ' + $sc.Name)
    $env:FAKE_R_SCENARIO = $sc.Scenario
    $env:FAKE_R_RESULT_ROOT = $resultRoot
    $childArgs = '-NoProfile -ExecutionPolicy Bypass -File "{0}" -Config "{1}" -RscriptPath "{2}"' -f $launcherCopy, $configPath, $fakeRscript
    if ($sc.SkipDep) { $childArgs += ' -SkipDependencyCheck' }
    $res = Invoke-CapturedProcess -FileName $psExe -Arguments $childArgs
    $stdoutText = ConvertTo-MatchText $res.Stdout
    $stderrText = ConvertTo-MatchText $res.Stderr
    Write-Host "--- scenario $($sc.Name): exit=$($res.ExitCode) expected=$($sc.ExpectCode)"
    Write-Check ($res.ExitCode -eq $sc.ExpectCode) "$($sc.Name): exit code is $($sc.ExpectCode)" "got exit code $($res.ExitCode)"
    if ($sc.ExpectStdout) {
      foreach ($text in $sc.ExpectStdout) {
        Write-Check ($stdoutText -like "*$text*") "$($sc.Name): stdout contains '$text'" "stdout was: $($res.Stdout)"
      }
    }
    if ($sc.ExpectStderr) {
      foreach ($text in $sc.ExpectStderr) {
        Write-Check ($stderrText -like "*$text*") "$($sc.Name): stderr keeps '$text'" "stderr was: $($res.Stderr)"
      }
    }
  }
} finally {
  Remove-Item Env:\FAKE_R_SCENARIO -ErrorAction SilentlyContinue
  Remove-Item Env:\FAKE_R_RESULT_ROOT -ErrorAction SilentlyContinue
  # Remove only the directory this script created, and only after verifying it
  # is a direct child of TEMP with the expected name prefix.
  $rootFull = [System.IO.Path]::GetFullPath($testRoot)
  $leaf = Split-Path -Leaf $rootFull
  $isDirectChild = $rootFull.StartsWith($tempBase + '\') -and ($rootFull.Substring($tempBase.Length + 1) -notmatch '\\')
  if ($isDirectChild -and $leaf -like 'launcher test *' -and (Test-Path -LiteralPath $rootFull)) {
    Remove-Item -LiteralPath $rootFull -Recurse -Force -ErrorAction SilentlyContinue
    Write-Host "cleaned up temp root: $rootFull"
  } else {
    Write-Host "WARNING: temp root left in place (safety check failed): $rootFull"
  }
}

Write-Host ""
Write-Host "RESULT: passed=$script:Passed failed=$script:Failed"
if ($script:Failed -gt 0) { exit 1 }
exit 0
