# Spherical Designs with (t+1)² Points

[Read the paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Download the verification ZIP](https://github.com/ydyzn123-netizen/spherical-designs-verification/raw/refs/heads/main/spherical-designs-verification.zip) · [中文说明](README.zh-CN.md)

This repository accompanies the 44-page manuscript *Spherical Designs with (t+1)² Points*. The paper presents a computer-assisted proof of the existence of an equal-weight spherical $t$-design on $\mathbb{S}^2$ with exactly $(t+1)^2$ distinct points for each positive integer $t$. Section 9 derives an additional bound for consecutive cardinalities.

The [verification directory](verification/) contains the same files as the ZIP named in Section 8.2. You can inspect the source, integer inputs and recorded results directly on GitHub.

## Check the files

With Python 3, run the following commands from a fresh checkout.

```sh
cd verification
python inventory.py
```

If you downloaded only the verification ZIP, extract it and run `python inventory.py` in the extracted directory. The script uses the Python standard library to check file hashes, point counts and coverage of the recorded results. **Recomputing the mathematical bounds requires running the individual verifiers.** The [reproduction instructions](verification/README.md) list their commands, dependencies, compiler settings and arithmetic assumptions. Some computations regenerate tables or logs, so keep a clean copy.

## Find a calculation

| Manuscript | Files | Scope |
| --- | --- | --- |
| Sections 3–4 | [Latitude checks](verification/uniform/bridge/) | 25 parameter intervals |
| Sections 5–6 | [Polar estimates](verification/uniform/arc/) | Orders 1–309 and initial errors |
| Section 7 | [High orders](verification/uniform/wind/) | Orders 310 and above |
| Appendix A | [Symmetric configurations](verification/101-256/) | Degrees 101–256 |
| Appendix B | [Paired polygons](verification/257-300/) | Degrees 257–300 |
| Appendix C | [Grouped orders](verification/301-999/) | Degrees 301–999 |

Degrees 1–100 use reference [3] of the manuscript. The uniform estimates cover degrees from 999 onward, with degree 999 also covered in Appendix C. The integer data describe approximate starting configurations. The paper gives the argument for exactness.

## Build the paper

From the repository root, run the following commands with a LaTeX distribution that includes pdfLaTeX.

```sh
cd paper
pdflatex main.tex
pdflatex main.tex
pdflatex main.tex
```

The source includes its bibliography. Compiling in this directory replaces the checked-in PDF, so use a separate copy of `main.tex` to preserve the original. [SHA256SUMS](SHA256SUMS) records the checksums of the distributed PDF, TeX source and verification archive.
