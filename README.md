# Nash-Exact

[简体中文](README.zh-CN.md) · [中文使用说明](工具使用说明.md) · [Changelog](CHANGELOG.md)

**v0.1.0-alpha · Research preview** · Maintained by Shicheng Cao

Nash-Exact enumerates extreme Nash equilibrium pairs of finite two-player games using exact rational arithmetic. It also describes maximal Nash subsets in degenerate games. For some structured matrices it can count the pairs or retrieve a particular pair without listing all preceding results.

## Try a game

**Windows x64.** [Download the portable package](https://github.com/StarrynightOrlando/Nash-Exact/releases/tag/v0.1.0-alpha). Extract the entire `Nash-Exact-v0.1.0-alpha-Win64.zip` portable package. Run `启动精确求解器.cmd` to open the Chinese interface in a local browser. Select a matrix and click **开始计算** (Start). Download any results you want to keep, then click **停止服务** (Stop service). Closing the tab alone leaves the local server running.

**From source.** Use CPython 3.13 with assertions enabled. The Python methods use the standard library. Run these commands from the repository root.

```sh
python -B solve.py cases/rational
python -B solve.py cases/paper75 --count
python -B solve.py cases/w-1-2-15 --subset-count
python -B desktop.py
```

The portable package includes its own interpreter. Replace `python` with `.\runtime\python.exe` in PowerShell.

| Example | Expected result |
| --- | --- |
| `cases/rational` | One pair. Each player mixes equally, with payoffs `1/12` and `-9/14`. |
| `cases/paper75` | 75 extreme pairs for a 6 × 6 game. |
| `cases/w-1-2-15` | Four extreme pairs in one maximal Nash subset. The game has infinitely many equilibria. |

## Input and output

A text file starts with the row and column counts `m n`. It then gives both `m × n` payoff matrices in row order, first the row player's matrix, then the column player's matrix in the same orientation. Integers, fractions and finite decimals are accepted. Here is `cases/rational`.

```text
2 2
-1/3 1/2
1/2 -1/3

5/7 -2
-2 5/7
```

The default JSON output gives the probability vectors `x` and `y` and the expected payoffs on the original scale. Keep rational strings exact when reading the output. The count excludes the artificial origin pair.

| Goal | Flag |
| --- | --- |
| Inspect the selected algorithm and direct access support | `--inspect` |
| Count extreme pairs or also count maximal Nash subsets | `--count` or `--subset-count` |
| Request pairs at indices 0 through 4 | `--slice 0:5` |
| Request the first maximal subset and a sample pair | `--subset-index 0` |
| Examine connected components, isolated equilibria and face counts | `--geometry` |
| Export extreme pairs as JSON Lines with the summary on stderr | `--jsonl` |

CLI and JSON indices start at zero. The browser starts at one. Use the same input, method and version when revisiting an index. See `python -B solve.py --help` for the available methods.

## Check a result

With a POSIX shell or PowerShell 7, save a small complete result and compare it with exhaustive basis enumeration.

```sh
python -B solve.py cases/rational --method auto > result.json
python -B verify_output.py cases/rational result.json --compare bases
python -B selftest.py
```

In Windows PowerShell 5.1, use `| Set-Content -Encoding utf8 result.json` instead of `> result.json`. The verifier checks the probabilities, payoffs, best responses and extremality of each supplied pair. Look for `"full_set_compared": true` in the verification report to confirm that the full sets were compared. Verifying a slice only checks the returned pairs and, with `--compare`, the reported count.

Use `python -B selftest.py --full` for extended checks. The final `PASS` line lists the native backends tested. For an unmodified Windows portable package, `自检.cmd` also uses `--check-manifest` to verify the packaged files against `SHA256SUMS.txt`. Omit this flag after rebuilding.

## Choosing a method

The default `auto` route checks for structure, then uses a general method if needed. Its choice carries no speed or memory guarantee.

- The `blocks` method exploits a common block structure in the payoffs. Performance depends on the largest block. The `coupled` implementation uses type multiplicities and has an XP bound, so the polynomial exponent can grow with the parameters.
- Check `supports_direct_index` before using a large index. A fallback can enumerate every pair even for a count or a short slice. Large structured examples illustrate particular methods and do not predict performance on arbitrary games of the same size.
- Full output, verification and `--cross-check` can consume substantial memory and disk. Some backends buffer all results even with `--jsonl`. Use a small game first.
- The optional native methods `chain`, `eee`, `frontier` and `lrs` need positive integer entries at most 2,147,483,647 after normalization. The `frontier` method supports at most 62 row and column labels combined. The Python `bases` fallback can be slow.

## Optional Windows build

Use CPython 3.13, PowerShell and a GCC/G++ toolchain with GMP. Put the compilers on PATH or specify the toolchain directory containing `bin` with `-Toolchain` or `NASH_EXACT_TOOLCHAIN`. The build uses `py -3` by default. Pass `-Python` to choose another interpreter executable.

```powershell
.\build.ps1 -Controls -Portable
python -B selftest.py
```

## License

Original Nash-Exact code is available under the [MIT License](LICENSE). Bundled dependencies retain their own licenses. See [Third-party notices](THIRD_PARTY_NOTICES.md) for terms and source downloads.

## Research status

This is an experimental release. When reporting an issue, include the version, command, method, platform and a small input you can share publicly. OpenAI ChatGPT and Codex contributed extensively to algorithm development, implementation, testing and documentation.
