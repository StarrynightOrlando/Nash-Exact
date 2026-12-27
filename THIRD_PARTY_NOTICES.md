# Third-party notices for Nash-Exact

The MIT license covers the original Nash-Exact code. Each third-party component retains its own copyright and license. Keep its notices with any redistribution. Paths under `bin/` and `runtime/` refer to the Windows x64 portable bundle.

## lrslib 0.73 and lrsNash

The optional `bin/lrs.exe` is a separate lrsNash program from [David Avis and the lrslib contributors](https://cgm.cs.mcgill.ca/~avis/C/lrs.html). Its source is distributed under the [GNU GPL version 2](licenses/lrslib/COPYING) or later, subject to the notices in the individual source files.

The [original lrslib archive](source/vendor/lrs.tgz) includes the source used for this executable. The [build script](build.ps1) shows the compiler options and source files. To rebuild with MSYS2 UCRT64, GCC, GMP and Python 3.12 or later available, run `.\build.ps1 -Controls -Portable` in PowerShell.

## GNU MP 6.3.0

The native programs use the GNU Multiple Precision Arithmetic Library through `bin/libgmp-10.dll` and, for C++, `bin/libgmpxx-4.dll`. The library is distributed here under the [GNU LGPL version 3](licenses/GNU/COPYING.LESSER) or later. See also the [GNU GPL version 3](licenses/GNU/COPYING). You may replace the DLLs with interface-compatible modified builds. The terms of Nash-Exact permit reverse engineering to debug those modifications.

- [MSYS2 UCRT64 GMP package details and source links](https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-gmp)
- [MSYS2 source package for release 6.3.0-3, including build instructions and patches](https://mirror.msys2.org/mingw/sources/mingw-w64-gmp-6.3.0-3.src.tar.zst)
- [GNU MP 6.3.0 upstream source archive](https://gmplib.org/download/gmp/gmp-6.3.0.tar.xz)

## Windows compiler runtimes

The portable executables use MSYS2 UCRT64 GCC 16.2.0. The following licenses and exceptions accompany the runtime components.

| Component | Terms |
| --- | --- |
| GCC runtime code | [GPL v3](licenses/gcc/COPYING3) and [GCC Runtime Library Exception](licenses/gcc/COPYING.RUNTIME) |
| `libgcc_s_seh-1.dll` | [GPL v3](licenses/libgcc/COPYING3) and [runtime exception](licenses/libgcc/COPYING.RUNTIME) |
| `libstdc++-6.dll` | [GPL v3](licenses/libstdc++/COPYING3) and [runtime exception](licenses/libstdc++/COPYING.RUNTIME) |
| `libwinpthread-1.dll` | [winpthreads notices](licenses/libwinpthread/COPYING) |
| MinGW-w64 runtime | [CRT notices](licenses/crt/COPYING), [runtime terms](licenses/crt/COPYING.MinGW-w64-runtime.txt) and [MinGW-w64 terms](licenses/crt/COPYING.MinGW-w64.txt) |

## CPython 3.13.7

The Windows package includes a private Python runtime assembled for the launcher, with the interpreter, standard library bytecode in `python313.zip` and Windows extension modules. The source distribution uses a separately installed interpreter.

The portable bundle includes `runtime/LICENSE.txt` with the Python license and notices for components including the Microsoft runtime, OpenSSL, libffi and bzip2. [Additional notices](licenses/ADDITIONAL-NOTICES.txt) cover components including Expat, libmpdec and zlib.

- [CPython 3.13.7 source and Windows distributions](https://www.python.org/downloads/release/python-3137/)
- [Python 3.13 license and incorporated software](https://docs.python.org/3.13/license.html)
