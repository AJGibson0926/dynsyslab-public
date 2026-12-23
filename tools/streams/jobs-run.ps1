# Runner for jobs.ps1 (do not call directly). Claims slots, runs the command with a timeout, records the exit code, the CPU
# of the whole process tree (sampled every second at first and then every 10 s, so the record is live) and a result cache keyed by command plus input files.
param($Name,$Dir)
$cj = Join-Path $Dir "$Name.cmd.json"; $json = Join-Path $Dir "$Name.json"
$spec = Get-Content $cj -Raw | ConvertFrom-Json
$Max = [int]$spec.max; $slots = [Math]::Max(1, [int]$spec.threads)
$me = Get-Process -Id $PID
function Save($h) { $t = "$json.tmp"; $h | ConvertTo-Json | Set-Content $t; Move-Item $t $json -Force }
$h = @{ name=$Name; cmd=@($spec.cmd); pid=$PID; pstart=$me.StartTime.ToString('o'); state='queued'; submitted=(Get-Date).ToString('o'); slots=$slots; progress=$spec.progress; output=$spec.output; timeout=$spec.timeout }
Save $h
$out = Join-Path $Dir "$Name.out"; $err = Join-Path $Dir "$Name.err"
$resultFile = if ($spec.output) { $spec.output } else { $null }

# Result cache: the key is the hash of the command line, the working directory and the content of every named input file.
$cacheDir = Join-Path $Dir 'cache'; $key = $null
if (@($spec.cachekeys).Count -gt 0) {
  $parts = @(@($spec.cmd) -join [char]0x1f; $spec.cwd)
  foreach ($f in @($spec.cachekeys)) { $parts += if (Test-Path $f) { (Get-FileHash $f -Algorithm SHA256).Hash } else { 'missing' } }
  $sha = [Security.Cryptography.SHA256]::Create()
  $key = ($sha.ComputeHash([Text.Encoding]::UTF8.GetBytes(($parts -join "`n"))) | ForEach-Object { $_.ToString('x2') }) -join ''
  $h.cachekey = $key.Substring(0,16)
  if (Test-Path (Join-Path $cacheDir "$key.ok")) {
    Copy-Item (Join-Path $cacheDir "$key.out") $out -Force
    if ($resultFile -and (Test-Path (Join-Path $cacheDir "$key.result"))) { Copy-Item (Join-Path $cacheDir "$key.result") $resultFile -Force }
    $h.state='done'; $h.exit=0; $h.cached=$true; $h.start=(Get-Date).ToString('o'); $h.end=$h.start; Save $h; exit 0
  }
}

# Slots: the sum of the slots of the running jobs plus this job's must not exceed the limit.
$mx = New-Object System.Threading.Mutex($false,'Global\dynsyslab-jobs')
while ($true) {
  [void]$mx.WaitOne()
  $used = 0
  foreach ($f in Get-ChildItem $Dir -Filter *.json -File | Where-Object { $_.Name -notlike '*.cmd.json' -and $_.Name -ne "$Name.json" }) {
    try { $j = Get-Content $f.FullName -Raw | ConvertFrom-Json } catch { continue }
    if ($j.state -eq 'running') { $p = Get-Process -Id $j.pid -ErrorAction SilentlyContinue
      if ($p -and $p.StartTime.ToString('o') -eq $j.pstart) { $used += $(if ($j.slots) { [int]$j.slots } else { 1 }) } } }
  if ($used + $slots -le $Max) { $h.state='running'; $h.start=(Get-Date).ToString('o'); Save $h; $mx.ReleaseMutex(); break }
  $mx.ReleaseMutex()
  if (-not $spec.queue) { $h.state='done'; $h.exit=98; Save $h; exit 98 }
  Start-Sleep 30
}

# CPU of the tree rooted at $root: each process's last seen CPU time is kept, so children that have exited still count.
$seen = @{}
function Sample-Tree($root) {
  $kids = @{}
  foreach ($q in Get-CimInstance Win32_Process -Property ProcessId,ParentProcessId) { $pp = [int]$q.ParentProcessId; if (-not $kids.ContainsKey($pp)) { $kids[$pp] = @() }; $kids[$pp] += [int]$q.ProcessId }
  $todo = New-Object System.Collections.Queue; $todo.Enqueue([int]$root); $guard = @{}
  while ($todo.Count) { $id = $todo.Dequeue(); if ($guard.ContainsKey($id)) { continue }; $guard[$id] = 1
    $pr = Get-Process -Id $id -ErrorAction SilentlyContinue
    if ($pr) { try { $k = "$id-$($pr.StartTime.Ticks)"; $c = $pr.TotalProcessorTime.TotalSeconds; if (-not $seen.ContainsKey($k) -or $seen[$k] -lt $c) { $seen[$k] = $c } } catch {} }
    if ($kids.ContainsKey($id)) { foreach ($c2 in $kids[$id]) { $todo.Enqueue($c2) } } }
  [math]::Round(($seen.Values | Measure-Object -Sum).Sum, 1)
}
function Quote-Arg($s) { if ($s -eq '' -or $s -match '[\s"]') { '"' + ($s -replace '(\\*)"','$1$1\"' -replace '(\\+)$','$1$1') + '"' } else { $s } }

$exe = $spec.cmd[0]; $args2 = @($spec.cmd | Select-Object -Skip 1)
$ec = 97; $sw = [Diagnostics.Stopwatch]::StartNew()
try {
  $sp = @{ FilePath=$exe; WorkingDirectory=$spec.cwd; NoNewWindow=$true; PassThru=$true; RedirectStandardOutput=$out; RedirectStandardError=$err }
  if ($args2.Count) { $sp.ArgumentList = @($args2 | ForEach-Object { Quote-Arg $_ }) -join ' ' }
  $p = Start-Process @sp
  try { $p.PriorityClass = 'BelowNormal' } catch {}
  $null = $p.Handle
  $h.rootpid = $p.Id; Save $h
  $timedOut = $false
  $lastSave = [datetime]::MinValue; $lastSample = [datetime]::MinValue
  while (-not $p.WaitForExit(1000)) {
    $gap = if ($sw.Elapsed.TotalSeconds -lt 60) { 1 } else { 10 }   # every second for the first minute (short jobs), then every 10 s
    if (((Get-Date) - $lastSample).TotalSeconds -ge $gap - 0.5) { $h.cpu = Sample-Tree $p.Id; $lastSample = Get-Date }
    if (((Get-Date) - $lastSave).TotalSeconds -ge $(if ($sw.Elapsed.TotalSeconds -lt 60) { 2 } else { 10 })) { $h.beat = (Get-Date).ToString('o'); Save $h; $lastSave = Get-Date }
    if ([int]$spec.timeout -gt 0 -and $sw.Elapsed.TotalSeconds -ge [int]$spec.timeout) {
      & taskkill /PID $p.Id /T /F | Out-Null; $timedOut = $true; $null = $p.WaitForExit(15000); break }
  }
  $ec = if ($timedOut) { 124 } else { $p.ExitCode }
  try { $c = Sample-Tree $p.Id; $r = $p.TotalProcessorTime.TotalSeconds; $h.cpu = [math]::Round([math]::Max($c, $r), 1) } catch {}
  if ($timedOut) { "TIMEOUT after $([int]$sw.Elapsed.TotalSeconds) s (limit $($spec.timeout) s)" | Add-Content $err }
} catch { $_.Exception.Message | Set-Content $err; }
if ($ec -eq 0 -and $key) {
  New-Item -ItemType Directory -Force $cacheDir | Out-Null
  Copy-Item $out (Join-Path $cacheDir "$key.out") -Force
  if ($resultFile -and (Test-Path $resultFile)) { Copy-Item $resultFile (Join-Path $cacheDir "$key.result") -Force }
  'ok' | Set-Content (Join-Path $cacheDir "$key.ok")
}
$h.state='done'; $h.exit=$ec; $h.end=(Get-Date).ToString('o'); Save $h
