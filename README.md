# Set Partitions with Big Blocks

This review candidate accompanies *Set Partitions with Big Blocks: A Computer-Assisted Proof of Real-Rootedness for j = 4*. A partition of n labels contributes one factor of t for each block with at least four elements. The theorem gives floor(n/4) distinct negative zeros in every row. The effective contour argument starts at n = 1251.

Research lead: Hualei Li. Research assistance: Rongji Sui. AI assistance: ChatGPT.

## Read the proof

The compiled paper is [big-blocks-j4.pdf](paper/big-blocks-j4.pdf). Section 2 handles finite rows, Sections 3–8 prove the saddle continuation and integral estimates, Section 9 counts roots and Section 10 maps the verifiers to the proof. The paper discusses the overlap with Fang's effective all-row and directed-interlacing notes. [Contribution record](docs/contributions.md)

## Verify from a clean extraction

Run in the top directory on Linux x86-64 with the LP64 ABI.

```sh
bash verify.sh
```

The script checks every listed file against SHA256SUMS, creates a fresh directory under TMPDIR (default /tmp), prints that directory, compiles the sources there and stops on a failing command or assertion. The last line after success is `PASS all proof stages`. Each named stage has a log in that directory. The check requires no network after the dependencies have been installed. Reserve several minutes and space for the uncompressed tables, compilers and working files.

The tested environment used Bash, gzip, GNU coreutils, Python 3.12.14, mpmath 1.3.0, SciPy 1.17.0, SymPy 1.14.0, GCC/G++ 14.2.0, GMP 6.3.0 with the C and C++ headers, MPFR 4.2.2 (libmpfr.so.6), and MPFI 1.5.4 (libmpfi.so.0). The MPFI adapter declares the corresponding LP64 ABI. A Python virtual environment with these packages is sufficient for the Python side; the C runtime libraries must also be present. A typical Python setup is

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
bash verify.sh
```

The native stages use C++17, assertions, gradual underflow and no fast math. Keep compiler options from the script. MPFI is required even on CPUs without AVX-512. The execution explicitly disables Python optimization. The floating root predictor only proposes middle-chart brackets; the enclosing interval tests decide acceptance.

## Inputs

| File | Decoded format | How it is checked |
|---|---|---|
| data/roots.tsv.gz | Whitespace-separated n, interval index, left and right positive hexadecimal dyadics, left and right signs. The index starts at one. | Two GMP coefficient constructions, order tests, integer Horner signs and exact table length. For n=4 the record brackets v=14 between 12 and 16. |
| data/radial.tsv.gz | Mass-layer index, radial interval index, left and right integer endpoints in units of 1/10,000,000. | The MPFI verifier reads 8 × 3968 ordered records, rechecks strict endpoint signs, each bracket and its joins, and covers the actual angular intervals. The binary64 verifier constructs proposals afresh. |

[Certificate map and expected results](docs/certificates.md)

## Build the manuscript

Install pdfLaTeX, Latin Modern, amsmath, amsthm, amssymb, microtype, geometry, booktabs, array, xcolor and hyperref in a working TeX distribution. No bibliography processor or online files are required.

```sh
bash paper/build.sh
```

The result is paper/build/main.pdf. Typesetting and certificate verification are separate entry points. A successful mathematical replay requires the full verifier.

## License and citation

Original verification code (`checks/`, `verify.sh`, `paper/build.sh`) is available under the [MIT License](LICENSE-MIT). Original manuscript text, LaTeX source, documentation, and certificate data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [LICENSE](LICENSE) for scope and exclusions. Third-party dependencies and cited material retain their respective terms.

Please cite the manuscript using [CITATION.cff](CITATION.cff), with the commit or release version used. The contribution record identifies research assistance and substantive AI assistance. This is a review manuscript, not a peer-reviewed publication.
