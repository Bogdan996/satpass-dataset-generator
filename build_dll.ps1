# build_dll.ps1 - compile ckernels.dll via gcc (MSYS2 ucrt64)
param(
    [int]$NObs = 60,
    [string]$OutputName = "ckernels.dll"
)
$ErrorActionPreference = "Stop"

$here = Split-Path -Parent $MyInvocation.MyCommand.Definition
$gcc  = "C:\tools\msys64\ucrt64\bin\gcc.exe"
if (-not (Test-Path $gcc)) {
    $gccCmd = Get-Command gcc.exe -ErrorAction SilentlyContinue
    $gcc = if ($gccCmd) { $gccCmd.Source } else { $null }
}
if (-not $gcc) { throw "gcc not found. Install MSYS2 ucrt64 and add gcc to PATH." }

$cDir = Join-Path $here "src\satpass_gen\c"
$out   = Join-Path $here $OutputName

$cFiles = @(
    (Join-Path $cDir "kernels.c"),
    (Join-Path $cDir "rng.c"),
    (Join-Path $cDir "sampler.c"),
    (Join-Path $cDir "propagator.c"),
    (Join-Path $cDir "geometry.c"),
    (Join-Path $cDir "state_builder.c"),
    (Join-Path $cDir "pass_finder.c"),
    (Join-Path $cDir "features.c"),
    (Join-Path $cDir "generator.c")
)

foreach ($f in $cFiles) {
    if (-not (Test-Path $f)) { throw "Missing source: $f" }
}

Write-Host "gcc  : $gcc"
Write-Host "out  : $out"
Write-Host "files: $($cFiles.Count) C files"
Write-Host "n_obs: $NObs"

& $gcc -O3 -Wall -Wextra -fopenmp -shared -fPIC "-DGEN_N_OBS=$NObs" -o $out @cFiles -lm
if ($LASTEXITCODE -ne 0) { throw "Build failed (exit $LASTEXITCODE)" }

# Загрузчик ищет DLL в каталоге пакета: копируем туда же (корень — для релизов).
$pkgDir = Join-Path $here "src\satpass_gen"
$pkgDll = Join-Path $pkgDir "ckernels.dll"
Copy-Item $out $pkgDll -Force
Write-Host "copied: $pkgDll"

# Рантайм OpenMP (libgomp + libwinpthread) бандлим рядом с DLL, иначе загрузка
# падает на машинах без MSYS2 или при MSYS2 в нестандартном месте (напр. CI).
$gccBin = Split-Path $gcc -Parent
foreach ($depName in @("libgomp-1.dll", "libwinpthread-1.dll")) {
    $depSrc = Join-Path $gccBin $depName
    if (Test-Path $depSrc) {
        Copy-Item $depSrc (Join-Path $pkgDir $depName) -Force
        Copy-Item $depSrc (Join-Path $here $depName) -Force
        Write-Host "copied runtime: $depName"
    }
}

$fileSize = (Get-Item $out).Length / 1MB
Write-Host "OK: $out built ($([math]::Round($fileSize, 1)) MB)"
