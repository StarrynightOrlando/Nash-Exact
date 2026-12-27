Nash-Exact enumerates extreme equilibrium pairs of two-player bimatrix games using exact rational arithmetic. This first research preview includes a command-line solver, a local Chinese browser interface, example matrices and an output verifier. Some structured games support direct counts and indexed queries.

**Windows x64**  
Extract the entire portable ZIP. Run `自检.cmd` to check the file manifest and examples, then open `启动精确求解器.cmd`. Use **停止服务** to stop the local server.

**Checks and scope**  
The source passed the extended self-test on Linux with CPython 3.13, both with Python alone and with all four native backends built from source. The 5 × 6 and 6 × 6 examples matched exhaustive basis enumeration at 39 and 75 pairs. This checks those instances only. The Windows runtime and binaries were preserved from the supplied build and checked for byte equality. The repackaged Windows launcher has not been tested on Windows in this release check.

Original code is available under MIT. See [third-party notices](https://github.com/StarrynightOrlando/Nash-Exact/blob/v0.1.0-alpha/THIRD_PARTY_NOTICES.md) and the [GMP build source](https://mirror.msys2.org/mingw/sources/mingw-w64-gmp-6.3.0-3.src.tar.zst).

SHA-256 of `Nash-Exact-v0.1.0-alpha-Win64.zip`  
`63e50d4fc4c77e39ef2418fa15423328d66e9519808c569b61de115b30115dcb`
