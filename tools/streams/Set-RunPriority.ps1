<#
.SYNOPSIS
  Keeps long-running DynSysLab processes at a chosen priority and out of Windows power throttling.
.DESCRIPTION
  Every 20 s, sets each running process whose executable path matches -PathLike (and, optionally, whose
  command line matches -CommandLike) to -Priority, and turns off EcoQoS power throttling for it, so a
  detached sweep server is not parked on efficiency cores. Run in the background for the life of a sweep.
.EXAMPLE
  .\tools\streams\Set-RunPriority.ps1 -PathLike '*sweep-bin*' -CommandLike '*sweep*serve*' -Priority BelowNormal -Hours 48
#>
param(
  [Parameter(Mandatory)] [string] $PathLike,
  [string] $CommandLike = '*',
  [ValidateSet('Idle','BelowNormal','Normal')] [string] $Priority = 'BelowNormal',
  [double] $Hours = 24
)
Add-Type -Namespace DynSysLab -Name Power -MemberDefinition @'
[StructLayout(LayoutKind.Sequential)] public struct State { public uint Version; public uint ControlMask; public uint StateMask; }
[DllImport("kernel32.dll", SetLastError=true)] public static extern bool SetProcessInformation(IntPtr h, int cls, ref State s, uint size);
public static bool NoThrottle(IntPtr h) { var s = new State { Version = 1, ControlMask = 1, StateMask = 0 };
  return SetProcessInformation(h, 4, ref s, (uint)System.Runtime.InteropServices.Marshal.SizeOf(typeof(State))); }
'@
$done = @{}
$end = (Get-Date).AddHours($Hours)
while ((Get-Date) -lt $end) {
  Get-CimInstance Win32_Process | Where-Object { $_.ExecutablePath -like $PathLike -and $_.CommandLine -like $CommandLike } | ForEach-Object {
    $p = Get-Process -Id $_.ProcessId -ErrorAction SilentlyContinue
    if ($p -and -not $done.ContainsKey($p.Id)) {
      try { $p.PriorityClass = $Priority; $ok = [DynSysLab.Power]::NoThrottle($p.Handle); $done[$p.Id] = 1
            "$(Get-Date -Format HH:mm:ss) $($p.Id) $Priority, throttling off: $ok" } catch {}
    }
  }
  Start-Sleep -Seconds 20
}
