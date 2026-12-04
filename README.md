# A Counterexample to a Conjecture of Z.-W. Sun: n = 62191

**Author:** Rares Sahleanu, ETH Zurich (<rsahleanu@ethz.ch>)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24832039.svg)](https://doi.org/10.5281/zenodo.24832039)

This repository contains a short paper, its LaTeX source, and all programs and data needed to check the result.

**Paper:** [`paper.pdf`](paper.pdf)
(*A Counterexample to a Conjecture of Z.-W. Sun on Primes of the Form 3·2^(φ(k)/2+φ(m)/8)+1*)

## Summary

Let φ be Euler's totient function. Z.-W. Sun conjectured that every integer n > 25 can be written as
n = k + m with positive integers k and m such that

    3 * 2^(phi(k)/2 + phi(m)/8) + 1

is prime (first assertion of Conjecture 3.27(ii) in "Conjectures on representations involving primes",
[arXiv:1211.1588](https://arxiv.org/abs/1211.1588)). He verified this for all n up to 50,000.

**Result.** The conjecture is false: n = 62191 has no such representation.
Moreover, every n with 25 < n < 62191 has one, so 62191 is the smallest counterexample.

## Contents

| Path | Description |
|------|-------------|
| `paper.pdf` | The paper |
| `paper/` | LaTeX source of the paper (`paper.tex`, `src/`, `macros/`, `bib/`) |
| `code/verify1.py` | Check 1 (`gmpy2`): explicit factor via gcd with the product of all primes below 10^6, then Fermat test to base 3 |
| `code/verify2.py` | Check 2 (`python-flint`, `numpy`, `sympy`): prime factor below 10^6, then Euler test |
| `code/verify3.py` | Check 3 (Python standard library only): gcd, then Fermat test to base 7 |
| `code/verify1_62191.log`, `code/verify2_62191.log` | One certificate per exponent (checkpoint files of checks 1 and 2; delete them to recompute everything) |
| `code/check_minimality.py` | Shows that every n with 25 < n < 62191 has a representation (Python standard library only) |
| `CITATION.cff`, `.zenodo.json` | Citation and archive metadata |

## How to reproduce the result

All commands are run inside the `code/` directory.

```bash
cd code
```

Check 1 and check 2 need a few Python packages:

```bash
pip install gmpy2 python-flint numpy sympy
```

Check 1 (the arguments are `n` and the number of processes):

```bash
python3 verify1.py 62191 2
```

Check 2:

```bash
python3 verify2.py 62191 2
```

Check 3 (no packages needed; the argument is the number of processes):

```bash
python3 verify3.py 8
```

Minimality of 62191 (no packages needed, a few minutes):

```bash
python3 check_minimality.py
```

Checks 1 and 2 read the provided `.log` files and finish quickly. Without the `.log` files, each of them
takes about 10 to 15 minutes on two processor cores. Check 3 always computes everything from scratch and takes about 13 minutes with 8 processes.
Each program prints a final line that starts with `RESULT:`.

## How to build the paper

A LaTeX installation with `latexmk` and the `IEEEtran` class is required.

```bash
make
```

## How to cite

Please cite the paper. It is archived on Zenodo. The DOI [10.5281/zenodo.24832039](https://doi.org/10.5281/zenodo.24832039)
always points to the latest version; version 1.0.0 has the DOI [10.5281/zenodo.24832040](https://doi.org/10.5281/zenodo.24832040).

```bibtex
@misc{sahleanu2026sun,
  author    = {Sahleanu, Rares},
  title     = {A Counterexample to a Conjecture of {Z.-W. Sun} on Primes of the Form {$3\cdot 2^{\varphi(k)/2+\varphi(m)/8}+1$}},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.24832039},
  url       = {https://doi.org/10.5281/zenodo.24832039}
}
```

Machine-readable citation data is in [`CITATION.cff`](CITATION.cff).

## License

- Paper (text, PDF and LaTeX source in `paper/`): [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/)
- Programs and data in `code/`: MIT License, see [`LICENSE`](LICENSE)
