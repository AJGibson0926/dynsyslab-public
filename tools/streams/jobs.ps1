<#
.SYNOPSIS  Compute queue with a global slot limit (default 6 = half of 12 logical cores).
.EXAMPLE
  jobs.sh submit qc47 -- py -3.12 -I qc.py 47                  # refuses when the slots are full
  jobs.sh submit qc49 --queue --timeout 7200 --threads 2 -- py -3.12 -I qc.py 49
  jobs.sh submit atlas --progress atlas.progress.json --output atlas.json --resume --cache-key cone.json setup.json -- atlas.exe ...
  jobs.sh status ; jobs.sh wait qc47 ; jobs.sh kill qc47
Options (before the "--"): --queue (wait for a free slot), --timeout SECONDS (kill the tree, exit 124), --threads N (the job
counts as N slots), --max N (slot limit, default $env:JOBS_MAX or 6), --progress FILE (a file whose last line is a JSON
heartbeat; status shows it), --output FILE (the result file; default NAME.out), --resume (skip when the last run exited 0 and
the output exists), --cache-key FILE... (reuse the result of an identical command on identical input files).
Remote (REMOTE_JOBS.md): --remote runs an allowlisted dynsyslab-cli operation on the worker PC (-- OPERATION ARGS...), --remote-ok does so only when
every local slot is taken and the worker has free ones, --input FILE... names the files to send (relative, content-addressed), --expect FILE a result to
bring back, --host NAME a worker host. status/wait/kill treat remote jobs like local ones.
Records live in research/_jobs/NAME.json of the main checkout (git-ignored; JOBS_DIR overrides). Jobs run at BelowNormal, never High.
#>
$a = @($env:JOBS_ARGS -split [char]0x1f | Where-Object { $_ -ne '' })
$Verb = $a[0]; $Name = $a[1]; $Rest = @($a | Select-Object -Skip 2)
$ErrorActionPreference = 'Stop'
$Root = if ($env:JOBS_ROOT) { $env:JOBS_ROOT } else { (Resolve-Path "$PSScriptRoot\..\..").Path }
$Dir = if ($env:JOBS_DIR) { $env:JOBS_DIR } else { Join-Path $Root 'research\_jobs' }
New-Item -ItemType Directory -Force $Dir | Out-Null
. (Join-Path $PSScriptRoot 'jobs-remote.ps1')
$Max = if ($env:JOBS_MAX) { [int]$env:JOBS_MAX } else { 6 }
$Cwd = if ($env:JOBS_CWD) { $env:JOBS_CWD } else { (Get-Location).Path }
function Read-Job($f) { for ($k = 0; $k -lt 5; $k++) { try { return (Get-Content $f -Raw | ConvertFrom-Json) } catch { Start-Sleep -Milliseconds 100 } }; $null }
function Test-Alive($j) {
  if (-not $j.pid) { return $false }
  $p = Get-Process -Id $j.pid -ErrorAction SilentlyContinue
  return [bool]($p -and $p.StartTime.ToString('o') -eq $j.pstart)
}
function Job-Files { Get-ChildItem $Dir -Filter *.json -File | Where-Object { $_.Name -notlike '*.cmd.json' } }
function Slots($j) { if ($j.slots) { [int]$j.slots } else { 1 } }
function Get-Live { Job-Files | ForEach-Object { Read-Job $_.FullName } | Where-Object { $_ -and -not $_.remote -and $_.state -eq 'running' -and (Test-Alive $_) } }
function Last-Line($f) { if (Test-Path $f) { $l = Get-Content $f -Tail 5 | Where-Object { $_.Trim() } | Select-Object -Last 1; if ($l -and $l.Length -gt 100) { $l.Substring(0,100) } else { $l } } }
# The last line of the progress file, shown as key=value pairs when it is a JSON object; '' when the file is absent or empty.
function Heartbeat($j) {
  if (-not $j.progress -or -not (Test-Path $j.progress)) { return '' }
  try {
    $l = Get-Content $j.progress -Tail 5 | Where-Object { $_.Trim() } | Select-Object -Last 1
    if (-not $l) { return '' }
    try { $o = $l | ConvertFrom-Json; $kv = foreach ($pr in $o.PSObject.Properties) { if ($pr.Value -isnot [System.Management.Automation.PSCustomObject] -and $pr.Value -isnot [array]) { "$($pr.Name)=$($pr.Value)" } }
          $s = ($kv | Select-Object -First 8) -join ' ' } catch { $s = $l }
    if ($s.Length -gt 110) { $s = $s.Substring(0,110) }
    return "[hb $s]"
  } catch { return '' }
}
function Summary($j) { $o = Join-Path $Dir "$($j.name).out"
  if (Test-Path $o) { $s = Select-String -Path $o -Pattern '^(SUMMARY|PASS|FAIL|RESULT)' | Select-Object -Last 1; if ($s) { return $s.Line } }; Last-Line $o }

switch ($Verb) {
 'submit' {
   $i = [array]::IndexOf($Rest, '--')
   if ($i -lt 0) { throw 'usage: submit NAME [options] -- CMD...' }
   $opt = @(if ($i -gt 0) { $Rest[0..($i-1)] }); $cmd = @($Rest[($i+1)..($Rest.Length-1)])
   $spec = @{ name=$Name; cmd=$cmd; cwd=$Cwd; queue=$false; timeout=0; threads=1; progress=''; output=''; resume=$false; cachekeys=@(); max=$Max; remote=$false; remoteok=$false; expect=@(); host='' }
   $inputs = @()
   for ($k = 0; $k -lt $opt.Count; $k++) {
     switch ($opt[$k]) {
       '--queue'    { $spec.queue = $true }
       '--resume'   { $spec.resume = $true }
       '--timeout'  { $spec.timeout = [int]$opt[++$k] }
       '--threads'  { $spec.threads = [int]$opt[++$k] }
       '--max'      { $spec.max = [int]$opt[++$k] }
       '--remote'    { $spec.remote = $true }
       '--remote-ok' { $spec.remoteok = $true }
       '--host'      { $spec.host = $opt[++$k] }
       '--expect'    { $spec.expect += $opt[++$k] }
       '--input'     { while ($k + 1 -lt $opt.Count -and $opt[$k+1] -notlike '--*') { $inputs += $opt[++$k] } }
       '--progress' { $spec.progress = $opt[++$k] }
       '--output'   { $spec.output = $opt[++$k] }
       '--cache-key' { $ks = @(); while ($k + 1 -lt $opt.Count -and $opt[$k+1] -notlike '--*') { $ks += $opt[++$k] }; $spec.cachekeys = $ks }
       default { throw "unknown option $($opt[$k])" }
     }
   }
   foreach ($f in 'progress','output') { if ($spec[$f] -and -not [IO.Path]::IsPathRooted($spec[$f])) { $spec[$f] = Join-Path $Cwd $spec[$f] } }
   $spec.cachekeys = @($spec.cachekeys | ForEach-Object { if ([IO.Path]::IsPathRooted($_)) { $_ } else { Join-Path $Cwd $_ } })
   if ($spec.threads -lt 1) { $spec.threads = 1 }; if ($spec.threads -gt $spec.max) { $spec.threads = $spec.max }
   $spec.expect = @($spec.expect | ForEach-Object { if ([IO.Path]::IsPathRooted($_)) { $_ } else { Join-Path $Cwd $_ } })
   $inputs = @($inputs | ForEach-Object { if ([IO.Path]::IsPathRooted($_)) { $_ } else { Join-Path $Cwd $_ } })
   if ($spec.remote -or $spec.remoteok) {   # relay to the other PC (jobs-remote.ps1); local mode below is unchanged
     $liveNow = @(Get-Live); $usedNow = 0; foreach ($l in $liveNow) { $usedNow += (Slots $l) }
     $localFull = ($usedNow + $spec.threads) -gt $spec.max
     if ($spec.remote -or ($localFull -and (Test-RemoteFree $spec.threads))) { Remote-Submit $spec $inputs $spec.host; exit 0 }
   }
   $json = Join-Path $Dir "$Name.json"
   $old = if (Test-Path $json) { Read-Job $json } else { $null }
   if ($old -and $old.state -in 'running','queued' -and (Test-Alive $old)) { throw "job $Name is already live" }
   $outFile = if ($spec.output) { $spec.output } else { Join-Path $Dir "$Name.out" }
   if ($spec.resume -and $old -and $old.state -eq 'done' -and "$($old.exit)" -eq '0' -and (Test-Path $outFile)) { "resumed $Name : exit 0 and output present, not rerun"; exit 0 }
   $live = @(Get-Live); $used = 0; foreach ($l in $live) { $used += (Slots $l) }
   if (-not $spec.queue -and ($used + $spec.threads) -gt $spec.max) { throw "refused: $used of $($spec.max) slots in use, job needs $($spec.threads) (use --queue)" }
   $spec | ConvertTo-Json -Depth 4 | Set-Content (Join-Path $Dir "$Name.cmd.json")
   $run = Join-Path $PSScriptRoot 'jobs-run.ps1'
   $al = @('-NoProfile','-ExecutionPolicy','Bypass','-File',$run,'-Name',$Name,'-Dir',$Dir)
   $p = Start-Process powershell -PassThru -WindowStyle Hidden -ArgumentList $al -RedirectStandardError (Join-Path $Dir "$Name.runner.log")
   try { $p.PriorityClass = 'BelowNormal' } catch {}
   for ($k=0; $k -lt 150 -and -not (Test-Path $json) -and -not $p.HasExited; $k++) { Start-Sleep -Milliseconds 200 }
   if (-not (Test-Path $json)) { throw "the runner did not start: $(Get-Content (Join-Path $Dir "$Name.runner.log") -Raw)" }
   "submitted $Name (runner PID $($p.Id), $($spec.threads) slot(s), $(if($spec.queue){'queued if full'}else{'running'}))"
 }
 'status' {
   foreach ($f in Job-Files) {
     $j = Read-Job $f.FullName; if (-not $j) { continue }; $alive = Test-Alive $j
     if ($j.remote -and $j.state -eq 'remote') { $j = Remote-Refresh $j }
     $st = if ($j.remote -and $j.state -eq 'remote') { "remote:$($j.rstate)$(if ($j.rhost) { '@' + $j.rhost })$(if ($j.rerr) { ' (link: ' + $j.rerr.Substring(0, [Math]::Min(40, $j.rerr.Length)) + ')' })" } elseif ($j.state -in 'running','queued') { if ($alive) { $j.state } else { 'LOST' } } else { "exit $($j.exit)" }
     if ($j.cached) { $st += ' (cached)' }
     $cpu = if ($j.cpu) { [int]$j.cpu } else { '' }
     $el = if ($j.start) { $e = if ($j.end) { [datetime]$j.end } else { Get-Date }; [int]($e - [datetime]$j.start).TotalSeconds } else { '' }
     $hb = if ($j.remote -and $j.hb) { "[hb $($j.hb.Substring(0, [Math]::Min(100, $j.hb.Length)))]" } else { Heartbeat $j }
     $tail = if ($hb) { $hb } else { Last-Line (Join-Path $Dir "$($j.name).out") }
     '{0,-18} {1,-9} pid {2,-6} slots {3,-2} cpu {4,6}s elapsed {5,6}s  {6}' -f $j.name,$st,$j.pid,(Slots $j),$cpu,$el,$tail
   }
 }
 'wait' {
   $json = Join-Path $Dir "$Name.json"
   $t0 = Get-Date
   while ($true) { $j = if (Test-Path $json) { Read-Job $json } else { $null }
     if (-not $j -and ((Get-Date) - $t0).TotalSeconds -gt 60) { "$Name has no record"; exit 98 }
     if ($j -and $j.remote -and $j.state -eq 'remote') { $j = Remote-Refresh $j }
     if ($j -and $j.state -eq 'done') { "$Name exit $($j.exit): $(Summary $j)"; exit [int]$j.exit }
     if ($j -and -not $j.remote -and -not (Test-Alive $j) -and $j.state -ne 'queued') { "$Name LOST: $(Last-Line (Join-Path $Dir "$Name.out"))"; exit 99 }
     Start-Sleep 20 }
 }
 'kill' {
   $j = Read-Job (Join-Path $Dir "$Name.json")
   if ($j.remote -and $j.state -eq 'remote') { Remote-Cancel $j } elseif ($j.rootpid) { & taskkill /PID $j.rootpid /T /F | Out-Null; "killed the tree of $Name" } else { "$Name has no running command" }
 }
 default { 'usage: jobs.sh submit NAME [--queue] [--timeout S] [--threads N] [--progress F] [--output F] [--resume] [--cache-key F...] -- CMD... | status | wait NAME | kill NAME' }
}
