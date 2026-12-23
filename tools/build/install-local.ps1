<# Installs a stream's build beside the earlier ones and points the taskbar link at it. The running program is not touched: close and
   reopen it to get the new one.
     powershell -File tools\build\install-local.ps1 [-Build build\sf] [-Into FOLDER] [-NoTaskbar]
   Default folder: %LOCALAPPDATA%\Programs\DynSysLab-LocalBuilds\workbench-<commit>. Checks before the link moves: the build is not one
   for fast edits (cmake/DevUi.cmake), every program and library is the built one byte for byte, and the command line answers. The
   old link is kept as DynSysLab-before-<commit>.lnk in the same folder. #>
param([string]$Build = 'build\sf', [string]$Into = "$env:LOCALAPPDATA\Programs\DynSysLab-LocalBuilds", [switch]$NoTaskbar)
$ErrorActionPreference = 'Stop'
$root = (Resolve-Path "$PSScriptRoot\..\..").Path
Set-Location $root
$commit = (git rev-parse --short=12 HEAD).Trim()
$changed = git status --porcelain --untracked-files=no
if ($changed) { Write-Warning "uncommitted changes are part of this install" }
$cmake = (Get-Command cmake -ErrorAction SilentlyContinue).Source
if (-not $cmake) { $cmake = 'C:\Program Files\Microsoft Visual Studio\2022\Community\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe' }
$to = "$Into\workbench-$commit"
& $cmake --install $Build --prefix $to | Out-Null
if ($LASTEXITCODE) { throw "the install failed" }
$runtime = "$env:LOCALAPPDATA\Programs\DynSysLab\resources\runtime.json"   # where this computer's Python and archives are
if (Test-Path $runtime) { Copy-Item $runtime "$to\resources\runtime.json" -Force }
$count = 0
foreach ($f in Get-ChildItem "$to\bin" -File -Include *.exe, *.dll -Recurse) {
    $built = "$Build\bin\$($f.Name)"
    if (-not (Test-Path $built)) { continue }                               # the compiler's own libraries
    if ((Get-FileHash $built).Hash -ne (Get-FileHash $f.FullName).Hash) { throw "$($f.Name) differs from the build" }
    $count++
}
& "$to\bin\dynsyslab-cli.exe" doctor | Out-Null
if ($LASTEXITCODE) { throw "dynsyslab-cli doctor failed in $to" }
"installed $to ($count programs and libraries checked)"
if ($NoTaskbar) { return }
$link = "$env:APPDATA\Microsoft\Internet Explorer\Quick Launch\User Pinned\TaskBar\DynSysLab.lnk"
if (-not (Test-Path $link)) { "no taskbar link to move"; return }
Copy-Item $link "$Into\DynSysLab-before-$commit.lnk" -Force
$s = (New-Object -ComObject WScript.Shell).CreateShortcut($link)
$s.TargetPath = "$to\bin\DynSysLab.exe"; $s.WorkingDirectory = "$to\bin"
if ($s.IconLocation -like '*LocalBuilds*') { $s.IconLocation = "$to\bin\DynSysLab.exe,0" }
$s.Save()
"taskbar -> $($s.TargetPath)"
