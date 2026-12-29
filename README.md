# Sharp Minimax Rates for One-Bit Mean Estimation with r Batches and s Intervals

Peiwei Wu and Qian Peng  
December 28, 2026

Corresponding author: Qian Peng (qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py) · [Citation](CITATION.cff)

## Minimax rate

Theorem 1 gives matching lower and upper bounds on the worst-case total number of independent observations needed for absolute error at most $\epsilon$ with probability at least $1-\delta$.

$$
n^*=\Theta_{p,r,\delta}\!\left(
\log(2M)+R_p(u)+\frac{(Mu^2)^{1/r}}{s}
\right).
$$

Each observation supplies one bit indicating membership in a union of at most $s$ intervals. Queries may depend on earlier batches. There is no feedback within a batch. The unknown scalar law satisfies $|\mu|\le\lambda$ and $\mathbb{E}|X-\mu|^p\le\sigma^p$. For fixed $p>1$, integer $r\ge2$ and $0<\delta<1/2$, the rate holds uniformly over $M=\lambda/\sigma\ge1$, $u=\sigma/\epsilon\ge16$ and integers $s\ge1$.

| Moment order | $R_p(u)$ |
| --- | --- |
| $p>2$ | $u^2$ |
| $p=2$ | $u^2\log u$ |
| $1<p<2$ | $u^{p/(p-1)}$ |

For $s=1$, one-sided thresholds alone attain the rate. With two batches their additional cost is $u\sqrt M$. More generally, the batch term equals the sum of the location and moment terms when $Mu^2=(s(\log(2M)+R_p(u)))^r$.

The paper proves both bounds directly. The references give the sequential and nonadaptive results that motivate the question about batches.

## Formalization

The Lean 4 companion proves Theorem 1, Lemmas 1–4 and the threshold guarantee in Section 7. Its main theorem, `OneBit.minimax_sample_size`, gives both bounds in the original units and shows that a protocol attains the least feasible cap. A seed fixes the batch tree. The proof averages over that seed and verifies integrability for the constructed protocols.

The formal proof uses a logarithmic test on the tree and a deterministic grid code for localization. In the threshold construction it uses a higher target for the cutoff and a variance bound of $6w$. The Python examples below check the constructions in the paper on finite inputs.

## Verification

Run these commands in the release directory. Both should exit with status 0.

```sh
OMP_NUM_THREADS=1 python3 -I -B verify.py
shasum -a 256 -c SHA256SUMS.txt
```

The script uses only the Python standard library and was tested with Python 3.9.6. It requires no downloads, external data or random seeds. Eight groups of exact finite checks supplement the proof.

| Paper section | Checks |
| --- | --- |
| 2–3 | 16,384 membership strings, 257 binary divergence bounds, 64 shared arrays and 512 transcript identities |
| 4 | 34,944 binary sets for the second-moment bound and 44 rare-event pairs |
| 5 | 7,884 digit checks with exact integration over grid shifts |
| 6 | 15,600 residue and piece evaluations and 180 conditional mean and variance checks |
| 7 | 16,689,836 threshold strata integrated in blocks of equal response probability |
| 8 | 1,140 budget examples on both sides of the transition |

The checksum manifest covers `CITATION.cff`, `README.md`, `main.pdf`, `main.tex` and `verify.py`. To rebuild the paper without changing any release file, run the following with a standard TeX Live installation. The bibliography is included in the source.

```sh
build_dir=$(mktemp -d)
cp main.tex "$build_dir/"
(
  cd "$build_dir" &&
  pdflatex -interaction=nonstopmode -halt-on-error main.tex &&
  pdflatex -interaction=nonstopmode -halt-on-error main.tex
)
printf 'Rebuilt paper at %s/main.pdf\n' "$build_dir"
```

## AI Disclosure

Peiwei Wu and Qian Peng conceived the research program, formulated the algorithmic framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.

## License

[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).
