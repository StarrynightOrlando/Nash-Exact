Third-party components in Nash-Exact

These notices apply to their respective components. The solver sources use
the Python standard library. The Windows x64 portable distribution includes
a CPython 3.13.7 runtime. Its license is in runtime/LICENSE.txt in the bundle.
CPython source is available at https://www.python.org/downloads/release/python-3137/

lrslib 0.73
The original source archive is source/vendor/lrs.tgz. The optional lrs
backend builds the lrsNash application from this archive. See lrslib/COPYING
and the individual source notices. To reproduce the build, see build.ps1.

GNU MP 6.3.0
The native programs use GMP via the shared libraries libgmp-10.dll and
libgmpxx-4.dll. The GNU licenses are in GNU/COPYING and GNU/COPYING.LESSER.
Source archive for GNU MP 6.3.0
https://gmplib.org/download/gmp/gmp-6.3.0.tar.xz

Windows compiler runtime libraries
The portable binaries were built with MSYS2 UCRT64 GCC 16.2.0. The folders
gcc, libgcc and libstdc++ contain the GNU licenses and GCC runtime exception.
The folders crt and libwinpthread contain MinGW-w64 runtime notices.
