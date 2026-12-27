# Nash-Exact 双矩阵精确均衡工具

[English](README.md) · [工具使用说明](工具使用说明.md) · [版本记录](CHANGELOG.md)

**v0.1.0-alpha · 研究预览版** · 维护者 Shicheng Cao

Nash-Exact 用精确有理数枚举有限双人博弈的极端纳什均衡对，也能描述退化博弈中的极大均衡子集。对具有特定结构的矩阵，可以直接计数或按编号取解，跳过前面的结果。

## 试算一个例子

**Windows x64 便携版**　[下载便携包](https://github.com/StarrynightOrlando/Nash-Exact/releases/tag/v0.1.0-alpha)，完整解压 `Nash-Exact-v0.1.0-alpha-Win64.zip`，双击 `启动精确求解器.cmd`，浏览器会打开本机中文界面。选取样例后点击 **开始计算**。先下载要保留的结果，再点 **停止服务**。仅关闭标签页，后台服务仍会运行。

**从源码运行**　建议使用 CPython 3.13 并保持断言开启。Python 算法仅依赖标准库。在项目根目录执行以下命令，最后一条会启动浏览器界面。

```sh
python -B solve.py cases/rational
python -B solve.py cases/paper75 --count
python -B solve.py cases/w-1-2-15 --subset-count
python -B desktop.py
```

使用便携包时，在 PowerShell 中将 `python` 替换为 `.\runtime\python.exe`。

| 样例 | 预期结果 |
| --- | --- |
| `cases/rational` | 一个均衡对，双方都各以一半概率选择两个行动，收益分别为 `1/12` 和 `-9/14`。 |
| `cases/paper75` | 6 × 6 博弈，共 75 个极端均衡对。 |
| `cases/w-1-2-15` | 4 个极端均衡对属于 1 个极大均衡子集。这个退化博弈有无穷多个均衡。 |

## 输入与输出

文本首行写行列数 `m n`。随后按行写两张 `m × n` 收益矩阵，先行玩家、再列玩家，两张表方向一致。支持整数、分数和有限小数。下面是 `cases/rational` 的内容。

```text
2 2
-1/3 1/2
1/2 -1/3

5/7 -2
-2 5/7
```

默认的 JSON 输出包含双方概率向量 `x`、`y` 和原始收益尺度下的期望收益。程序以字符串表示精确分数，计数不含人工原点对。

| 目标 | 参数 |
| --- | --- |
| 查看自动选择的算法和能否直接按编号访问 | `--inspect` |
| 只数极端对，或同时统计极大均衡子集 | `--count` 或 `--subset-count` |
| 查询编号 0 至 4 的极端对 | `--slice 0:5` |
| 查看首个极大子集和一对样例策略 | `--subset-index 0` |
| 分析连通分支、孤立均衡和各维面数 | `--geometry` |
| 逐行输出 JSON，汇总写入标准错误 | `--jsonl` |

命令行和 JSON 从 0 编号，网页从 1 编号。复查同一编号时，请使用相同输入、算法和版本。用 `python -B solve.py --help` 查看全部参数。

## 核验结果

在 PowerShell 7 或 POSIX shell 中，可以先导出一份小型完整结果，再用全基枚举核对。

```sh
python -B solve.py cases/rational --method auto > result.json
python -B verify_output.py cases/rational result.json --compare bases
python -B selftest.py
```

在 Windows PowerShell 5.1 中，将第一行的 `> result.json` 改为 `| Set-Content -Encoding utf8 result.json`。核验器逐对检查概率、收益、最佳反应和极点条件。报告中 `full_set_compared` 为 `true` 时，已对照完整解集。抽样只能验证所列均衡，加上 `--compare` 可另算总数。

扩展自检使用 `python -B selftest.py --full`。通过时，末行 `PASS` 会列出已测试的原生后端。原版便携包的 `自检.cmd` 还会通过 `--check-manifest` 核对 `SHA256SUMS.txt` 中的原始文件。自己重新编译后请省略这个选项。

## 使用范围

- `auto` 根据可识别的结构选择方法，必要时回退到通用算法。它不保证耗时或内存最小。
- `blocks` 的成本受最大区块影响。`coupled` 采用局部类型重数枚举，当前为 XP 算法，参数增大时多项式次数可能上升。
- 大编号查询前请查看 `supports_direct_index`。部分算法在计数或抽样时仍可能枚举全部解。大型样例展示特定结构下的能力，一般博弈的成本可能高很多。
- 完整输出、核验和 `--cross-check` 可能耗费大量内存与磁盘。即使选择 `--jsonl`，部分后端依然先收集全部解。
- 原生方法 `chain`、`eee`、`frontier` 和 `lrs` 要求正整数化后的元素不超过 2,147,483,647。`frontier` 最多支持行列合计 62 个标号。Python 全基枚举 `bases` 可用于小例复核。

## 可选的 Windows 编译步骤

请准备 CPython 3.13、PowerShell 和含 GMP 的 GCC/G++ 工具链。将编译器加入 PATH，或用 `-Toolchain` 参数或 `NASH_EXACT_TOOLCHAIN` 环境变量指定包含 `bin` 的工具链目录。构建脚本默认用 `py -3`，也可用 `-Python` 指定解释器路径。

```powershell
.\build.ps1 -Controls -Portable
python -B selftest.py
```

## 软件许可

Nash-Exact 自有代码采用 [MIT 许可](LICENSE)。随附组件保留各自的许可，详见[第三方许可及源码链接](THIRD_PARTY_NOTICES.md)。

## 研究状态

当前版本供研究试用。反馈问题时，请附版本、命令、方法、系统环境和可公开分享的小型输入。OpenAI ChatGPT 与 Codex 深度参与了算法开发、程序实现、测试和文档编写。
