# Exact Verifiers for OpenRSI Physics Commons

Standalone, dependency-free Python standard-library (`python3 -I`) exact and certified-interval verifiers for open problems in [OpenRSI Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons).

## Included Verifiers

| Problem | Title | Field | Arithmetic & Soundness | Directory |
|---|---|---|---|---|
| **PC-14809** | All-copy undistillability of the Werner–Hadamard key-state product | Quantum Information | Exact $\mathbb{Q}(\sqrt{2})[i]$ (`fractions.Fraction`), pivoted $LDL^\dagger$ PSD proofs, factorized multi-copy Schmidt-rank-$\le 2$ evaluation | [`verifiers/PC-014809/`](verifiers/PC-014809/) |
| **PC-14807** | Optimal one-way QBER threshold for the six-state protocol | Quantum Information | Rigorous rational interval arithmetic (`fractions.Fraction`), Schur–Weyl $SU(2)$ + Weyl residual eigenvalue certification, exact rational $LDL^T$ POVM verification | [`verifiers/PC-014807/`](verifiers/PC-014807/) |

## Author

- **Junhao Chen** — SIGS, Tsinghua University ([https://yisuanwang.github.io/](https://yisuanwang.github.io/), `@yisuanwang`)

## License

- Code (`*.py`): Apache-2.0
- Documentation and data (`*.md`, `*.txt`, `*.json`): CC BY 4.0
