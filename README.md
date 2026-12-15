# Alternating forms on prescribed partial spreads and the twelve-deletion threshold for distance-three stabilizers

Bryan Sanchez · Preprint · Version 1.0.1

[Zenodo preprint](https://doi.org/10.5281/zenodo.25243542) · [GitHub release v1.0.1](https://github.com/Brsanch/partial-spread-stabilizers/releases/tag/v1.0.1)

The release includes [paper.pdf](https://github.com/Brsanch/partial-spread-stabilizers/releases/download/v1.0.1/paper.pdf) and the [complete archive](https://github.com/Brsanch/partial-spread-stabilizers/releases/download/v1.0.1/partial-spread-stabilizers-v1.0.1.zip). File checksums are in [SHA256SUMS](SHA256SUMS).

[Read the paper](paper.pdf) · [LaTeX source](paper.tex) · [Length-65 matrix](ququart65.csv)

The problem is to make a prescribed partial spread support commuting stabilizer checks. For full-minimum-rank linear graph families with even block dimension $t$, slope dimension $D>t$ and $s^{t/2}>2$, every target in the original exterior span survives any twelve graph deletions. Thirteen deletions can exclude zero. The paper separates prescribed sites from constructions that choose the surviving sites. Earlier scalar lengths and lengthening results are credited in the introduction.

## Reproduce the finite computations

Run from the directory containing the paper.

```sh
python3 verify.py
```

Use Python 3.10 or later with assertions enabled. Only the standard library is needed. Tested with CPython 3.12.3. The run is offline and reads the distributed files without modifying them.

The command checks every entry of `SHA256SUMS` and runs both programs. Missing files, checksum differences or failed mathematical checks cause a nonzero exit. Checksums identify this distribution and do not authenticate its origin.

- [sections.py](sections.py) regenerates the ternary section orbits, partial configurations and incidence counts. It checks the three exceptional representatives, supplied sign witnesses, rank tests, missing targets and the example with one replaced column. The 28,314 objects counted are labelled pairs of a set and a maximizing section.
- [constructions.py](constructions.py) checks the small Fourier inequalities by rational arithmetic, the small masks, the five-row adjustment through alphabet size 16 and the binary four-space examples in slope dimensions 5 through 8. It regenerates the 65-site matrix byte for byte, checks its syndromes and verifies the distance-two construction at length 66.

The signed witnesses and short masks are checked by substitution. The programs do not search for them. Section 9 describes the mathematical inputs. In particular the upper bound 132 is taken from the partial-spread literature. At binary redundancy 11 the paper leaves lengths 130 through 132 undecided. The coding bounds concern stabilizers.

## Files and citation

Use [CITATION.cff](CITATION.cff) for citation metadata and [llms.txt](llms.txt) for a plain-text guide. The manuscript is self-contained LaTeX with an inline bibliography. To typeset a separate copy, use three passes of pdfLaTeX on a copy of `paper.tex` in an empty directory. The supplied PDF was built with pdfTeX 1.40.27 in TeX Live 2025. Its digest identifies the supplied file. Rebuilding it at a different time can change the PDF metadata.

[LICENSE](LICENSE) covers the Python programs under MIT and the article, documentation and data under CC BY 4.0.
