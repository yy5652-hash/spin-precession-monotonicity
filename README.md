# Strict monotonicity of the spin scores in the equally spaced three-angle precession protocol

**Yi Yu**

Zenodo: [doi:10.5281/zenodo.24696671](https://doi.org/10.5281/zenodo.24696671) (version 1.0; all versions: [doi:10.5281/zenodo.24696670](https://doi.org/10.5281/zenodo.24696670))

For the equally spaced three-angle variant of Tsirelson's precession protocol on a spin-\(j\) system, Zaw and Scarani conjectured (their Eq. (35)) that the maximal score is nondecreasing along \(j=3n\) and nonincreasing along \(j=3n+3/2\). We prove both statements in strict form. The score operator is reduced exactly to three signed Cauchy matrices, one per residue of \(j-m_z\) modulo \(3\), and the residue-zero block is shown to dominate. In the integer branch a residue-theorem identity represents the folded Gram matrix as \(I/9\) plus a positive Laplace-kernel matrix, and an entrywise comparison of consecutive Gram matrices gives strict increase for every \(n\ge0\) without computation. In the half-integer branch the shifted Gram matrix is an integral operator with positive kernels. A Perron-vector pairing with explicit constants proves strict decrease for \(n\ge10000\), and a rigorous exact-arithmetic certificate covers \(0\le n<10000\). The certificate is supplied with replay code and was replayed with two different rigorous arithmetic methods (exact integers and Arb ball arithmetic).

**Files**
- `PAPER_spin.pdf` and `PAPER_spin.tex`
- `anc/`: scripts, recorded outputs and SHA-256 checksums; see `anc/README.md` for the replay command.
- The three witness streams `anc/outputs/prefix/*.u64le.gz` (about 250 MB) exceed GitHub's file-size limit. They are included in the Zenodo archive; alternatively regenerate them with `./run_all.sh --fresh` in `anc/` (about 11 minutes on one core). Their SHA-256 entries remain in `anc/SHA256SUMS`.

**Review.** AI-assisted reviews only. GPT-6 Pro (OpenAI) and a Claude referee (Anthropic) reviewed the release version; their findings were applied in this version, and both confirmed the final changes. **There has been no human peer review.**

**AI use.** Anthropic Claude Code (Claude Opus 5.5) and OpenAI Codex (GPT-6.2) were used for derivations, scripts, checks and writing; OpenAI ChatGPT (GPT-6 Pro) for referee reports and literature checks; DeepSeek for applying the agreed referee edits. The author is responsible for the content.

**License.** The paper and the README files: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The scripts and data in `anc/`: MIT (see `LICENSE`).
