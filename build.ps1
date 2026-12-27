# Build the optional Windows x64 backends with MSYS2 UCRT64 and GMP.
param(
    [string]$Toolchain = $env:NASH_EXACT_TOOLCHAIN,
    [string]$OutDir = "bin",
    [switch]$Portable,
    [switch]$Controls,
    [string]$Python
)
$ErrorActionPreference = 'Stop'
$originalPath = $env:Path
Push-Location -LiteralPath $PSScriptRoot
try {
    if ($Toolchain) {
        $tools = (Resolve-Path -LiteralPath (Join-Path $Toolchain 'bin')).Path
        if (!(Test-Path -LiteralPath "$tools/g++.exe")) {
            throw 'Toolchain must be the root of a GCC toolchain containing bin/g++.exe'
        }
        $env:Path = "$tools;$originalPath"
    }
    $cpp = (Get-Command -Name g++.exe -CommandType Application).Source
    $bin = Split-Path -Parent $cpp
    $out = [System.IO.Path]::GetFullPath([System.IO.Path]::Combine($PSScriptRoot, $OutDir))
    [System.IO.Directory]::CreateDirectory($out) | Out-Null
    [System.IO.Directory]::CreateDirectory("$PSScriptRoot/tmp/build") | Out-Null
    $flags = @('-O3', '-std=c++17')
    if (!$Portable) { $flags += '-march=native' }

    $targets = [ordered]@{chain='chain.cpp'; eee='eee_m.cpp'}
    if ($Controls) { $targets['frontier'] = 'source/frontier.cpp' }
    foreach ($target in $targets.GetEnumerator()) {
        $name = $target.Key
        $src = $target.Value
        & $cpp @flags $src -lgmpxx -lgmp -o "tmp/build/$name.exe"
        if ($LASTEXITCODE) { throw "Compilation failed for $name" }
        Copy-Item -LiteralPath "tmp/build/$name.exe" -Destination $out
    }

    if ($Controls) {
        $cc = (Get-Command -Name gcc.exe -CommandType Application).Source
        $lrs = 'source/vendor/lrs.tgz'
        if ((Get-FileHash -LiteralPath $lrs -Algorithm SHA256).Hash -ne 'C49A4EBD856183473D1D5A62785FCDFE1057D5D671D4B96F3A1250EB1AFE4E83') {
            throw 'lrslib source mismatch'
        }
        $pythonArgs = @()
        if (!$Python) {
            $Python = 'py'
            $pythonArgs += '-3'
        }
        $extract = "import tarfile,sys; f=tarfile.open(sys.argv[1]); f.extractall('tmp/build',members=[i for i in f if i.isfile()],filter='data')"
        & $Python @pythonArgs -B -c $extract $lrs
        if ($LASTEXITCODE) { throw 'lrslib extraction failed. Use -Python with a Python 3.12+ executable.' }
        Push-Location -LiteralPath 'tmp/build/lrslib-073'
        try {
            & $cc -O3 -std=gnu11 -DTIMES -DSIGNALS -Ilrsarith-011 -DGMP lrsnash.c lrsnashlib.c lrslib.c lrsarith-011/lrsgmp.c lrsdriver.c -lgmp -o ../lrs.exe
            if ($LASTEXITCODE) { throw 'Compilation failed for lrsNash' }
            Copy-Item -LiteralPath '../lrs.exe' -Destination $out
        } finally {
            Pop-Location
        }
    }

    foreach ($name in 'libgcc_s_seh-1.dll','libgmp-10.dll','libgmpxx-4.dll','libstdc++-6.dll','libwinpthread-1.dll') {
        if (Test-Path -LiteralPath "$bin/$name") {
            Copy-Item -LiteralPath "$bin/$name" -Destination $out
        }
    }
    Get-ChildItem -LiteralPath $out -Filter '*.exe' | Format-Table -Property Name,Length
} finally {
    $env:Path = $originalPath
    Pop-Location
}
