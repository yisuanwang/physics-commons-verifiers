# Exact Verifiers for OpenRSI Physics Commons

Standalone, dependency-free Python standard-library (`python3 -I`) exact and certified-interval verifiers for open problems in [OpenRSI Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons).

## Included Verifiers

| Problem | Title | Field | Scope & Soundness | Directory |
|---|---|---|---|---|
| **PC-14809** | All-copy undistillability of the Werner–Hadamard key-state product | Quantum Information | Exact $\mathbb{Q}(\sqrt{2})[i]$ (`fractions.Fraction`) multi-copy Schmidt-rank-$\le 2$ witness verifier on $\Omega$; `PASS` / exit `0` reserved strictly for genuine negative witnesses on $\Omega$; explicit $64\times 64$ / $16\times 16$ self-checks and controls in `replay.py` | [`verifiers/PC-014809/`](verifiers/PC-014809/) |
| **PC-14807** | Optimal one-way QBER threshold for the six-state protocol | Quantum Information | Reproduction & bounded-block-length ($m \le 60$) verifier using rigorous rational interval arithmetic (`fractions.Fraction`), Schur–Weyl $SU(2)$ + Weyl residual eigenvalue certification, and bit-flip-symmetric exact rational $LDL^T$ POVM verification (cannot certify an improvement over current literature records) | [`verifiers/PC-014807/`](verifiers/PC-014807/) |

## Author

- **Junhao Chen** — SIGS, Tsinghua University ([https://yisuanwang.github.io/](https://yisuanwang.github.io/), `@yisuanwang`)

## License

- Code (`*.py`): Apache-2.0
- Documentation and data (`*.md`, `*.txt`, `*.json`): CC BY 4.0
