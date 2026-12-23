# Remote jobs for jobs.ps1 (dot-sourced; defines functions only). `submit --remote` / `--remote-ok` relays an allowlisted
# operation to the worker PC through `dynsyslab-cli queue rjob` (docs/architecture/REMOTE_JOBS.md) and keeps a record
# research/_jobs/NAME.json with state 'remote' (never 'running': the local runner counts only pid-bearing records).
# status, wait and kill refresh that record from the coordinator; outputs and stdout come back to the submit folder.
# Needs $Dir, $Cwd, $Root from jobs.ps1. The coordinator and token come from DYNSYSLAB_COORDINATOR / ~/.dynsyslab/.

function Get-RemoteCli {
  if ($env:DYNSYSLAB_CLI -and (Test-Path $env:DYNSYSLAB_CLI)) { return $env:DYNSYSLAB_CLI }
  foreach ($c in @((Join-Path $Root 'build\sf\bin\dynsyslab-cli.exe'), (Join-Path $Root 'build\bin\dynsyslab-cli.exe'))) { if (Test-Path $c) { return $c } }
  $g = Get-Command dynsyslab-cli -ErrorAction SilentlyContinue
  if ($g) { return $g.Source }
  throw 'no dynsyslab-cli found: set DYNSYSLAB_CLI to a copy of the bin folder build (the coordinator must run the same build)'
}
function Rel-Path($p, $cwd) {
  if (-not $p) { return $p }
  if (-not [IO.Path]::IsPathRooted($p)) { return ($p -replace '\\','/') }
  $full = [IO.Path]::GetFullPath($p); $base = [IO.Path]::GetFullPath($cwd).TrimEnd('\') + '\'
  if ($full.StartsWith($base, [StringComparison]::OrdinalIgnoreCase)) { return ($full.Substring($base.Length) -replace '\\','/') }
  throw "remote jobs only take paths under the submit folder: $p"
}
function Invoke-Rjob([string[]]$a, $cwd) {
  $cli = Get-RemoteCli
  Push-Location $cwd
  try { $out = & $cli queue rjob @a 2>&1; $code = $LASTEXITCODE } finally { Pop-Location }
  $text = ($out | ForEach-Object { "$_" }) -join "`n"
  if ($code -ne 0) { throw "queue rjob $($a[0]) failed: $text" }
  $text | ConvertFrom-Json
}
# Are there free remote slots right now? ($false when no coordinator or no worker polling.)
function Test-RemoteFree($need) {
  try { $c = Invoke-Rjob @('capacity') $Cwd; return ([int]$c.free -ge $need) } catch { return $false }
}
function Remote-Submit($spec, $inputs, $targetHost) {
  if ($spec.cmd.Count -lt 1) { throw 'usage: submit NAME --remote [--input F...] -- OPERATION ARGS...  (see: dynsyslab-cli queue rjob ops)' }
  $prev = Join-Path $Dir "$($spec.name).json"
  if (Test-Path $prev) { $o = Read-Job $prev; if ($o -and $o.remote -and $o.state -eq 'remote') { throw "job $($spec.name) is already live (remote)" } }
  $a = @('submit','--name',$spec.name)
  foreach ($f in $inputs) { $a += @('--input', (Rel-Path $f $Cwd)) }
  if ($spec.output) { $a += @('--expect', (Rel-Path $spec.output $Cwd)) }
  foreach ($f in @($spec.expect)) { $a += @('--expect', (Rel-Path $f $Cwd)) }
  if ($spec.progress) { $a += @('--heartbeat', (Rel-Path $spec.progress $Cwd)) }
  if ($spec.timeout -gt 0) { $a += @('--timeout', "$($spec.timeout)") }
  if ($spec.threads -gt 1) { $a += @('--threads', "$($spec.threads)") }
  if ($spec.cachekeys.Count -gt 0) { $a += @('--cache-key', (($spec.cachekeys | ForEach-Object { (Get-FileHash $_ -Algorithm SHA256).Hash }) -join '')) }
  if ($targetHost) { $a += @('--host', $targetHost) }
  # `-- dynsyslab-cli VERB ARGS` (runnable locally too) and `-- VERB ARGS` both mean the operation VERB.
  $cmd = @($spec.cmd)
  if ($cmd[0] -match '(^|[\\/])dynsyslab-cli(\.exe)?$') { $cmd = @($cmd | Select-Object -Skip 1) }
  $a += '--'; $a += $cmd
  $r = Invoke-Rjob $a $Cwd
  $now = (Get-Date).ToString('o')
  $rec = @{ name=$spec.name; cmd=@($spec.cmd); cwd=$Cwd; remote=$true; rid=$r.id; state='remote'; rstate=$r.state; submitted=$now; start=$now
            slots=0; progress=''; output=$spec.output; expect=@($spec.expect); timeout=$spec.timeout }
  $t = Join-Path $Dir "$($spec.name).json.tmp"; $rec | ConvertTo-Json | Set-Content $t; Move-Item $t (Join-Path $Dir "$($spec.name).json") -Force
  $sent = [int]$r.uploaded_bytes
  "submitted $($spec.name) remotely (job $($r.id), $($r.state)$(if($r.existing){', identical work already known'}), $sent bytes of input sent)"
}
# Updates a remote record from the coordinator; on completion brings back the outputs, stdout (.out) and stderr (.err).
function Remote-Refresh($j) {
  if (-not $j.remote -or $j.state -ne 'remote') { return $j }
  $path = Join-Path $Dir "$($j.name).json"; $h = @{}; foreach ($p in $j.PSObject.Properties) { $h[$p.Name] = $p.Value }
  try {
    $s = Invoke-Rjob @('status', $j.rid) $j.cwd
    $h.rstate = $s.state; $h.rhost = $s.host; $h.attempt = $s.attempt; $h.cpu = [double]$s.cpu; $h.hb = $s.heartbeat; $h.rerr = ''
    if ($s.state -in 'done','failed','cancelled') {
      if ($s.state -ne 'cancelled') {
        $tmp = Join-Path $Dir "$($j.name).fetch"; New-Item -ItemType Directory -Force $tmp | Out-Null
        [void](Invoke-Rjob @('fetch', $j.rid, '--into', $tmp) $j.cwd)
        foreach ($f in @($j.expect) + @($j.output | Where-Object { $_ })) {
          $rel = Rel-Path $f $j.cwd; $src = Join-Path $tmp $rel
          if (Test-Path $src) { $dst = Join-Path $j.cwd $rel; New-Item -ItemType Directory -Force (Split-Path $dst) | Out-Null; Copy-Item $src $dst -Force }
        }
        if (Test-Path (Join-Path $tmp 'stdout.txt')) { Copy-Item (Join-Path $tmp 'stdout.txt') (Join-Path $Dir "$($j.name).out") -Force }
        if (Test-Path (Join-Path $tmp 'stderr.txt')) { Copy-Item (Join-Path $tmp 'stderr.txt') (Join-Path $Dir "$($j.name).err") -Force }
        Remove-Item $tmp -Recurse -Force
      }
      $h.state = 'done'; $h.end = (Get-Date).ToString('o'); $h.exit = if ($s.state -eq 'done') { 0 } elseif ([int]$s.exit -gt 0) { [int]$s.exit } else { 1 }
      if ($s.error) { "REMOTE $($s.state): $($s.error)" | Add-Content (Join-Path $Dir "$($j.name).err") }
    }
  } catch { $h.rerr = "$($_.Exception.Message)" }
  $t = "$path.tmp"; $h | ConvertTo-Json -Depth 4 | Set-Content $t; Move-Item $t $path -Force
  [pscustomobject]$h
}
function Remote-Cancel($j) { [void](Invoke-Rjob @('cancel', $j.rid) $j.cwd); "cancelled $($j.name) on the coordinator (a running remote job stops at its next heartbeat)" }
