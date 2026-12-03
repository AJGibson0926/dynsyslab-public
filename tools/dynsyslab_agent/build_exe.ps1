# Build the standalone DynSysLab Agent (one folder, about 420 MB: most of it is the Claude Code engine the Agent SDK bundles).
#   powershell -ExecutionPolicy Bypass -File tools/dynsyslab_agent/build_exe.ps1 [-Python <python.exe>] [-Out <folder>]
param([string]$Python = 'python', [string]$Out = (Join-Path $PSScriptRoot '..\..\dist\agent'))
$ErrorActionPreference = 'Stop'
$tools = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
& $Python -m pip install -q -r (Join-Path $PSScriptRoot 'requirements.txt')
& $Python -m PyInstaller --noconfirm --clean --name DynSysLabAgent --console `
    --distpath $Out --workpath (Join-Path $Out 'work') --specpath (Join-Path $Out 'work') `
    --paths $tools `
    --collect-data claude_agent_sdk --collect-binaries claude_agent_sdk `
    --collect-submodules keyring --hidden-import keyring.backends.Windows `
    (Join-Path $PSScriptRoot '__main__.py')
if ($LASTEXITCODE -ne 0) { throw 'PyInstaller failed.' }
$exe = Join-Path $Out 'DynSysLabAgent\DynSysLabAgent.exe'
& $exe --version
Copy-Item -LiteralPath (Join-Path $PSScriptRoot "Start DynSysLab Agent.cmd") -Destination (Join-Path $Out "DynSysLabAgent")   # keeps the window open after exit
Write-Host "Built $exe"
