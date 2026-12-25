# 球面设计论文与验证材料

[论文 PDF](paper/main.pdf) · [LaTeX 源码](paper/main.tex) · [下载验证压缩包](https://github.com/ydyzn123-netizen/spherical-designs-verification/raw/refs/heads/main/spherical-designs-verification.zip) · [English](README.md)

本仓库收录 44 页论文 *Spherical Designs with (t+1)² Points* 及第 8.2 节所列的验证材料。论文给出一个计算机辅助证明，研究对每个正整数 $t$，能否在 $\mathbb{S}^2$ 上用恰好 $(t+1)^2$ 个互异点构成等权球面 $t$-设计。第 9 节进一步讨论连续整数点数的存在性。

## 核对文件

[verification 目录](verification/) 和独立验证 ZIP 的内容相同。若已下载整个仓库，在根目录运行以下命令。

```sh
cd verification
python inventory.py
```

若只下载了验证 ZIP，解压后直接在包含 `inventory.py` 的目录运行 `python inventory.py`。清单检查仅使用 Python 3 标准库，用于核对文件摘要、点数和已有运行记录的覆盖范围。

**要复算论文中的数学不等式，请按[验证说明](verification/README.md)逐项运行程序。** 部分程序会重新生成表格或写入日志，建议用新解压的副本复算。参考运行环境、算术假设和编译命令见论文第 28–29 页和第 44 页。

## 文件索引

| 论文章节 | 验证目录 | 内容 |
| --- | --- | --- |
| 第 3–4 节 | [bridge](verification/uniform/bridge/) | 25 个参数区间的纬度检验 |
| 第 5–6 节 | [arc](verification/uniform/arc/) | 1 至 309 阶的极区估计及初始误差 |
| 第 7 节 | [wind](verification/uniform/wind/) | 310 阶及以上的估计 |
| 附录 A | [101-256](verification/101-256/) | 对称构型 |
| 附录 B | [257-300](verification/257-300/) | 成对多边形 |
| 附录 C | [301-999](verification/301-999/) | 分组验证 |

1 至 100 次采用论文参考文献 [3] 的结果。大次数统一构造覆盖 999 次及以上，999 次也在附录 C 中验证。整数数据给出近似起始构型，精确点集的存在性由论文中的论证给出。

## 编译论文

将 `paper/main.tex` 复制到单独目录，用 pdfLaTeX 连续编译至交叉引用稳定。参考文献已包含在源码中。[SHA256SUMS](SHA256SUMS) 列出原始 PDF、LaTeX 源码和验证 ZIP 的文件摘要。
