[CmdletBinding()]
param([switch]$CheckOnly)
$ErrorActionPreference = 'Stop'
# Limit waits on each client. Do not terminate WSL, user workloads, or Docker Desktop.
function Test-LocalBuildClient {
    param([string]$Program,[string]$Arguments,[int]$TimeoutSeconds)
    $ci = [Diagnostics.ProcessStartInfo]::new()
    $ci.FileName = $Program
    $ci.Arguments = $Arguments
    $ci.UseShellExecute = $false
    $ci.CreateNoWindow = $true
    $ci.RedirectStandardOutput = $true
    $ci.RedirectStandardError = $true
    $proc = [Diagnostics.Process]::Start($ci)
    try {
        $out = $proc.StandardOutput.ReadToEndAsync()
        $err = $proc.StandardError.ReadToEndAsync()
        if (-not $proc.WaitForExit(1000*$TimeoutSeconds)) {
            if (-not $proc.HasExited) { try { $proc.Kill() } catch {} }
            throw "$Program $Arguments timed out after $TimeoutSeconds seconds. Left the services running."
        }
        if ($proc.ExitCode -ne 0) { return $false }
        return $true
    } finally { $proc.Dispose() }
}
$mutex = [Threading.Mutex]::new($false,'Local\LightningDockerReady')
try {
    try { $acquired = $mutex.WaitOne(0) } catch [Threading.AbandonedMutexException] { $acquired = $true }
    if (-not $acquired) { throw 'Another readiness check is already in progress.' }
    $wsl = Join-Path $env:SystemRoot 'System32\wsl.exe'
    $dockerHome = Join-Path $env:ProgramFiles 'Docker\Docker'
    $cli = Join-Path $dockerHome 'resources\bin\docker.exe'
    if (-not (Test-LocalBuildClient $wsl '-l -v --all' 30)) { throw 'WSL enumeration failed.' }
    if (-not (Test-LocalBuildClient $wsl '-d Ubuntu-22.04 --cd / --exec /bin/true' 60)) { throw 'Ubuntu-22.04 did not launch.' }
    'Ubuntu-22.04 ready'
    if (-not $CheckOnly -and -not (Get-Process -Name 'com.docker.backend','Docker Desktop' -ErrorAction SilentlyContinue)) {
        Start-Process -FilePath (Join-Path $dockerHome 'Docker Desktop.exe') -WindowStyle Hidden
    }
    $ready = $false
    $deadline = [DateTime]::UtcNow.AddSeconds(90)
    do {
        if (Test-LocalBuildClient $cli '--context desktop-linux version --format "{{.Server.Version}}"' 20) { $ready=$true; break }
        if ($CheckOnly) { break }
        Start-Sleep -Seconds 3
    } while ([DateTime]::UtcNow -lt $deadline)
    if (-not $ready) { throw 'Docker Desktop is unavailable. No services were stopped.' }
    if (-not (Test-LocalBuildClient $cli '--context desktop-linux ps -a -q' 15)) { throw 'Container enumeration failed.' }
    if (-not (Test-LocalBuildClient $cli '--context desktop-linux image inspect --format "{{.Id}}" sha256:62ddbd8edabe9d28ea71dd1082dc148163d63413eaee5180d160778b12c8fb13' 15)) { throw 'Local toolchain image unavailable.' }
    'Docker Desktop, container list and local ARM64 image ready'
} finally {
    if ($acquired) { $mutex.ReleaseMutex() }
    $mutex.Dispose()
}
