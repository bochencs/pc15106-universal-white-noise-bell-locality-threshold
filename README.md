# PC-15106: The Universal Bell-Locality Threshold under White Noise has Order $(\log d)^2/d^2$

**Author:** Bo Chen (University of Hong Kong)

Complete asymptotic resolution of OpenPhysics Commons problem **PC-15106** (PC-015106; Almeida, Pironio, Barrett, Tóth, and Acín, *Phys. Rev. Lett.* **99**, 040403, 2007).

## Main Result

Let $p_{\mathcal{M}}(d)$ denote the largest $p \in [0,1]$ such that $p\rho + (1-p)I_{d^2}/d^2$ admits a local hidden-variable model for every bipartite state $\rho$ on $\mathbb{C}^d \otimes \mathbb{C}^d$ and every finite Bell experiment from measurement class $\mathcal{M}$. There exist absolute constants $c, C > 0$ such that for all sufficiently large $d$,
$$c\frac{(\log d)^2}{d^2} \le p_{\mathrm{POVM}}(d) \le p_{\mathrm{PVM}}(d) \le p_{\mathrm{binary}}(d) \le C\frac{(\log d)^2}{d^2}.$$

- **Upper bound:** A maximally entangled state of Schmidt rank $r = \lceil 10^{12}\log d\rceil$ embedded in $\mathbb{C}^d \otimes \mathbb{C}^d$, measured by rank-one binary projectors, violates the Laplace-transform lower bound obeyed by any product mixture with relative-entropy budget $H = 3\log d$.
- **Lower bound:** A single setting-independent weighted Gaussian hidden-variable distribution reproduces all joint probabilities and single-party marginals for arbitrary pure (and by convexity mixed) states and arbitrary finite POVMs at visibility $p = \Omega((\log d)^2/d^2)$.

## Repository Contents

- `paper.pdf` / `paper/main.pdf` / `paper.tex` — Compiled manuscript and LaTeX source.
- `PROOF.md` — Full proof in Markdown.
- `check_15106.py` — Pure standard-library Python exact rational verification of scalar constants, light-coordinate moments, spherical fourth-moment inversion ($d = 2, 3, 4$), and 1,008 complex POVM joint probabilities.
- `check_output.txt` — Recorded output of `python3 check_15106.py`.
- `AI_TRAJECTORY.md` & `trace/session_trace.jsonl` — Sanitized AI-assisted derivation and independent-review trajectory (82 events).
- `CITATION.cff` & `SHA256SUMS` — Citation metadata and file checksums.
