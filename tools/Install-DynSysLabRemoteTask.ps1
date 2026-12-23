[CmdletBinding(SupportsShouldProcess)]
param(
    [Parameter(Mandatory)][ValidateSet('Coordinator','Worker')][string] $Role,
    [Parameter(Mandatory)][string] $Endpoint,
    [Parameter(Mandatory)][string] $TokenFile,
    [string] $Cli,
    [string] $ArchiveRoot,
    [string] $Scratch,
    [string] $Repo,
    [ValidateRange(0,128)][int] $Workers = 0,
    [switch] $Start
)

$ErrorActionPreference = 'Stop'
$token = (Get-Item -LiteralPath $TokenFile).FullName
if (-not (Test-Path -LiteralPath $token -PathType Leaf)) { throw 'TokenFile must name a file.' }
if ($Role -eq 'Coordinator') {
    if (-not $Cli -or -not $ArchiveRoot) { throw 'Coordinator needs Cli and ArchiveRoot.' }
    $Cli = (Get-Item -LiteralPath $Cli).FullName
    $ArchiveRoot = (Get-Item -LiteralPath $ArchiveRoot).FullName
}
if ($Role -eq 'Worker') {
    if (-not $Scratch) { throw 'Worker needs Scratch.' }
    $Scratch = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($Scratch)
}
$taskName = "DynSysLab Remote $Role"
$root = Join-Path $env:LOCALAPPDATA "DynSysLab\remote-$($Role.ToLowerInvariant())-task"
$configPath = Join-Path $root 'configuration.json'
$supervisor = Join-Path $root 'Run-DynSysLabRemoteTask.ps1'
$user = [Security.Principal.WindowsIdentity]::GetCurrent().Name
if ($PSCmdlet.ShouldProcess($user, "Install $taskName at logon")) {
    [void][IO.Directory]::CreateDirectory($root)
    Copy-Item -LiteralPath (Join-Path $PSScriptRoot 'Run-DynSysLabRemoteTask.ps1') -Destination $supervisor -Force
    @{
        schema = 'dynsyslab.remote-task/v1'
        role = $Role
        endpoint = $Endpoint
        token_file = $token
        cli = $Cli
        archive_root = $ArchiveRoot
        scratch = $Scratch
        workers = $Workers
        repo = $Repo
    } | ConvertTo-Json | Set-Content -LiteralPath $configPath -Encoding UTF8
    $powershell = Join-Path $env:SystemRoot 'System32\WindowsPowerShell\v1.0\powershell.exe'
    $action = New-ScheduledTaskAction -Execute $powershell -Argument (
        '-NoProfile -NonInteractive -WindowStyle Hidden -ExecutionPolicy Bypass -File "{0}" -Configuration "{1}"' -f $supervisor, $configPath
    )
    $trigger = New-ScheduledTaskTrigger -AtLogOn -User $user
    $principal = New-ScheduledTaskPrincipal -UserId $user -LogonType Interactive -RunLevel Limited
    $settings = New-ScheduledTaskSettingsSet -MultipleInstances IgnoreNew -StartWhenAvailable `
        -AllowStartIfOnBatteries -DontStopIfGoingOnBatteries -ExecutionTimeLimit ([TimeSpan]::Zero) `
        -RestartCount 5 -RestartInterval (New-TimeSpan -Minutes 1)
    Register-ScheduledTask -TaskName $taskName -Action $action -Trigger $trigger -Principal $principal -Settings $settings -Force | Out-Null
    if ($Start) { Start-ScheduledTask -TaskName $taskName }
    [pscustomobject]@{Task=$taskName; Configuration=$configPath; Started=[bool]$Start}
}
