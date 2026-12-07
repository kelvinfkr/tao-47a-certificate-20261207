# An explicit lower bound for the centered square maximal constant

The finite witness gives **C47 > 1.70700905654208317**. Its exact ratio exceeds the exact periodic limit of Pinho's round 10 by about 2.0571421067 × 10⁻⁷. The new certificate keeps all 3,537 atoms, their masses and both periods. It adds 5,112 rational rectangles to the original 21,380, for 26,492 exact witnesses. [Tao problem 47a](https://teorth.github.io/optimizationproblems/constants/47a.html) · [Pinho round 10](https://github.com/rpinho/math-certificates/tree/b0305555150c667fff78de0436c8066015c0065a/c47/round10)

## Reproduce

Run from this directory with Python 3.10 or later. The first command fetches the pinned public source and verifies its digest. The second independently verifies all witness masses, their containment and the union area, replays the finite bound and rejects a forged radius.

```sh
python3 prepare.py
shasum -a 256 -c round17/audit47/CANDIDATE-SHA256SUMS
python3 -B round17/audit47/verify_47a.py
```

The archive releases the new rectangles and exact finite-block parameters. The full reconstructed certificate has SHA-256 `f77189ff6cb84fc9fafa8057d37ae87d9254031e57469cf9247719bc3a95285d`.

## Finite construction

For a witness box of mass `m_B`, its rectangle of centers is covered by centered squares of radius `r` containing that box. The verifier checks `m_B > 4r^2` strictly. It then checks the same inequality at the enlarged radius `r + ε` using the rational `ε` supplied in the certificate.

Take a finite square block of `N = 10^14` copies per side of the periodic cell and replace each atom by a nonnegative smooth bump of the same mass supported at distance at most `ε` in the max norm. Discard three cells along the perimeter from the witness count. The interior witness boxes then use only included atoms. If `A` is the exact union area per cell and `M` is the cell mass, the ratio is `(A/M)((N-6)/N)^2`. Strict margins permit a level greater than one on the witness union. [Tomar, Lemma 6.2](https://doi.org/10.5281/zenodo.23716077)

Credit goes to Ricardo Pinho for the starting witness list, Charles Weill for the underlying measure, and André Röhrig for its earlier construction. The periodic construction follows T. S. Tomar and Yongxi Lin, with smoothing as in J. M. Aldaz. OpenAI Codex assisted with the search, exact replays and preparation. [Source credits](https://github.com/rpinho/math-certificates/blob/b0305555150c667fff78de0436c8066015c0065a/c47/round10/CREDITS.md)
