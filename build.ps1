# Native helpers for the Enigma research notebook. Run from PowerShell.
# This host is Zen 2. For a different AVX2 CPU pass its Zig CPU target.
[CmdletBinding()]
param(
    [string]$Cpu = 'znver2',
    [string]$Destination = 'build',
    [string[]]$Only = @(),
    [switch]$Test
)
$ErrorActionPreference = 'Stop'
$project = Split-Path -Parent $MyInvocation.MyCommand.Path
$python = Join-Path $project '.venv\Scripts\python.exe'
if (-not (Test-Path -LiteralPath $python)) {
    throw 'Make the local Python 3.12 environment and install requirements.txt first.'
}
$dest = Join-Path $project $Destination
$cache = Join-Path $project 'build\cache'
New-Item -ItemType Directory -Path $dest,$cache -Force | Out-Null
$previous = $env:ZIG_GLOBAL_CACHE_DIR
try {
    $env:ZIG_GLOBAL_CACHE_DIR = $cache
    $units = [ordered]@{}
    foreach ($f in Get-ChildItem -LiteralPath (Join-Path $project 'src') -Filter '*.c' -File) {
        if ($f.BaseName -ne 'menu') { $units[$f.BaseName] = @($f.BaseName) }
    }
    $units['menu'] = @('menu','-DLEGACY')
    $units['menu2'] = @('menu')
    $units['twins'] = @('menu','-DTWINS')
    foreach ($item in $Only) {
        if (-not $units.Contains($item)) {throw "Unknown native target $item"}
    }
    foreach ($name in $units.Keys) {
        if ($Only.Count -ne 0 -and $name -notin $Only) {continue}
        $definition = $units[$name]
        $source = Join-Path $project ("src\" + $definition[0] + '.c')
        $output = Join-Path $dest ($name + '.dll')
        $options = @('-m','ziglang','cc','-shared','-O3',"-march=$Cpu",'-Wall')
        if ($definition.Count -gt 1) { $options += $definition[1] }
        $options += @($source,'-o',$output)
        Write-Output "Building $name"
        & $python @options
        if ($LASTEXITCODE -ne 0) {throw "Compile failed for $name"}
    }
    if ($Test) {
        if ($Destination -ne 'build') {throw 'Native tests load the normal build directory.'}
        foreach ($t in @('machine.py','paths.py','replay.py test','rank.py','anchor.py test','twins.py test',
                       'fuzzy.py test','lex.py test','physical.py test','neighbor.py test','drift.py test',
                       'lanes.py test','pattern.py test','wire.py test','rolling.py test','cribs.py test',
                       'terms.py','compact.py','drop.py test','auditfast.py test','radius.py test','passage.py test',
                       'gapfix.py test','groupcert.py test')) {
            $command = $t.Split(' ')
            $command[0] = Join-Path $project ('src\' + $command[0])
            Write-Output "Checking $t"
            & $python @command
            if ($LASTEXITCODE -ne 0) {throw "Failed $t"}
        }
    }
} finally {
    $env:ZIG_GLOBAL_CACHE_DIR = $previous
}
