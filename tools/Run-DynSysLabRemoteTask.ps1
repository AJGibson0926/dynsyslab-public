[CmdletBinding()]
param([Parameter(Mandatory)][string] $Configuration)

$ErrorActionPreference = 'Stop'
$ProgressPreference = 'SilentlyContinue'
$config = Get-Content -Raw -LiteralPath $Configuration | ConvertFrom-Json
if ($config.schema -ne 'dynsyslab.remote-task/v1' -or $config.role -notin 'Coordinator','Worker') {
    throw 'Unsupported remote task configuration.'
}
$root = Split-Path -Parent (Get-Item -LiteralPath $Configuration).FullName
$log = Join-Path $root 'supervisor.log'

function Write-Status([string] $Message) {
    Add-Content -LiteralPath $log -Value ('{0:o} {1}' -f [DateTime]::UtcNow, $Message)
}

function Start-QuietCli([string] $Executable, [string[]] $CliArguments) {
    $quoted = foreach ($argument in $CliArguments) {
        # Start-Process joins arguments before invoking Windows CreateProcess.
        '"{0}"' -f ($argument -creplace '(\\*)"', '$1$1\"' -creplace '(\\+)$', '$1$1')
    }
    return Start-Process -FilePath $Executable -ArgumentList $quoted -WindowStyle Hidden -PassThru
}

function Read-WorkerStatus([string] $Scratch) {
    $status = Join-Path $Scratch 'worker-status.json'
    try {
        $record = Get-Content -Raw -LiteralPath $status | ConvertFrom-Json
        if ($record.state -in 'connecting','running','draining' -and $record.process_id) {
            return Get-Process -Id $record.process_id -ErrorAction SilentlyContinue |
                Where-Object ProcessName -eq 'dynsyslab-cli'
        }
    } catch {
        return $null
    }
}

function Install-WorkerBundle($Info, [uri] $Server, [hashtable] $Headers) {
    $digest = [string]$Info.build.digest
    $checksum = [string]$Info.sha256
    if ($digest -notmatch '\A[0-9a-f]{64}\z' -or $checksum -notmatch '\A[0-9a-f]{64}\z') {
        throw 'Coordinator returned invalid bundle digests.'
    }
    $version = Join-Path $root "build-$digest"
    $cachedCli = Join-Path $version 'dynsyslab-cli.exe'
    if (Test-Path -LiteralPath $cachedCli -PathType Leaf) {
        & $cachedCli queue bundle verify $version | Out-Null
        if ($LASTEXITCODE -eq 0) { return $cachedCli }
        throw "The installed bundle failed verification: $digest"
    }
    $staging = Join-Path $root ("staging-" + [Guid]::NewGuid().ToString('N'))
    $zip = "$staging.zip"
    try {
        $bundle = [uri]::new($Server, '/v1/bundle')
        Invoke-WebRequest -UseBasicParsing -Uri $bundle -Headers $Headers -MaximumRedirection 0 -TimeoutSec 300 -OutFile $zip
        $hash = [Security.Cryptography.SHA256]::Create()
        $stream = [IO.File]::OpenRead($zip)
        try {
            $observed = [BitConverter]::ToString($hash.ComputeHash($stream)).Replace('-', '')
        } finally {
            $stream.Dispose()
            $hash.Dispose()
        }
        if ($observed -ine $checksum) {
            throw 'The downloaded worker bundle did not match the advertised SHA-256.'
        }
        Add-Type -AssemblyName System.IO.Compression.FileSystem
        [IO.Compression.ZipFile]::ExtractToDirectory($zip, $staging)
        $temporaryCli = Join-Path $staging 'dynsyslab-cli.exe'
        & $temporaryCli queue bundle verify $staging | Out-Null
        if ($LASTEXITCODE -ne 0) { throw 'The worker bundle failed native verification.' }
        [IO.Directory]::Move($staging, $version)
        Write-Status "Installed verified worker build $digest"
        return $cachedCli
    } finally {
        Remove-Item -LiteralPath $zip -Force -ErrorAction SilentlyContinue
        if (Test-Path -LiteralPath $staging -PathType Container) {
            $resolved = (Get-Item -LiteralPath $staging).FullName
            $prefix = [IO.Path]::GetFullPath($root).TrimEnd('\') + '\'
            if ($resolved.StartsWith($prefix, [StringComparison]::OrdinalIgnoreCase)) {
                Remove-Item -LiteralPath $resolved -Recurse -Force
            }
        }
    }
}

if ($config.role -eq 'Coordinator') {
    $arguments = @('queue','coordinator','--listen',$config.endpoint,'--archive-root',$config.archive_root,
        '--token-file',$config.token_file)
    while ($true) {
        try {
            $child = Start-QuietCli $config.cli $arguments
            $child.WaitForExit()
            Write-Status "Coordinator process exited with code $($child.ExitCode)"
        } catch {
            Write-Status "Coordinator start failed: $($_.Exception.Message)"
        }
        Start-Sleep -Seconds 30
    }
}

$address = [string]$config.endpoint
if ($address -notmatch '^https?://') { $address = 'http://' + $address }
$server = [uri]$address
if ($server.Scheme -notin 'http','https' -or $server.UserInfo -or $server.Query -or $server.Fragment) {
    throw 'Invalid coordinator endpoint.'
}
[void][IO.Directory]::CreateDirectory($config.scratch)
$worker = $null
$workerCli = $null
$desired = $null
$desiredDigest = ''
$draining = $false
while ($true) {
    try {
        $headers = @{ 'X-DynSysLab-Token' = (Get-Content -Raw -LiteralPath $config.token_file).Trim() }
        $info = Invoke-RestMethod -Method Get -Uri ([uri]::new($server, '/v1/bundle/info')) -Headers $headers -MaximumRedirection 0 -TimeoutSec 20
        if ($info.build.digest -ne $desiredDigest) {
            $desired = Install-WorkerBundle $info $server $headers
            $desiredDigest = [string]$info.build.digest
        }
    } catch {
        Write-Status "Worker bundle check failed: $($_.Exception.Message)"
    }
    try {
        if ($worker -and $worker.HasExited) {
            Write-Status "Worker process exited with code $($worker.ExitCode)"
            $worker = $null
            $draining = $false
        }
        if ($desired -and $worker -and $desired -ne $workerCli -and -not $draining) {
            & $workerCli queue worker stop --scratch $config.scratch | Out-Null
            $draining = $LASTEXITCODE -eq 0
            if ($draining) { Write-Status 'Draining active chunks before switching builds' }
        }
        if ($desired -and -not $worker -and -not (Read-WorkerStatus $config.scratch)) {
            $arguments = @('queue','worker','--coordinator',$server.AbsoluteUri.TrimEnd('/'),
                '--token-file',$config.token_file,'--scratch',$config.scratch)
            if ($config.workers) { $arguments += @('--workers',[string]$config.workers) }
            if ($config.repo) { $arguments += @('--repo',[string]$config.repo) }
            $worker = Start-QuietCli $desired $arguments
            $workerCli = $desired
            Write-Status "Started verified worker build $desiredDigest"
        }
    } catch {
        Write-Status "Worker supervision failed: $($_.Exception.Message)"
    }
    Start-Sleep -Seconds 30
}
