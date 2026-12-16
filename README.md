# PC-000964 · Projected strain Sobolev inequality

**Partial result for unforced 3D incompressible Navier–Stokes on $\mathbb R^3$.** For viscosity $\nu>0$ and smooth divergence-free Schwartz data, the unique strong solution is global and smooth, with nonincreasing kinetic energy, whenever

$$\|u_0\|_2\|\nabla u_0\|_2\le216\sqrt2\,\pi^2\nu^2\approx3014.869334\,\nu^2.$$

The endpoint is included. With $K=\|u\|_2^2/2$ and $E=\|\nabla u\|_2^2/2$ (integrated norms), every such local solution satisfies

$$E'\le\frac{E^3}{11664\pi^4\nu^3}.$$

If its maximal strong existence time $T$ is finite, then

$$\|\nabla u(t)\|_2\ge(23328\pi^4)^{1/4}\nu^{3/4}(T-t)^{-1/4}.$$

This neither settles arbitrary-data regularity nor constructs a singularity. The product is invariant under Navier–Stokes scaling, but grows quadratically with data amplitude. No sharpness or priority claim is made.

## What changes the constant?

The Newton kernel restricted to compatible strains is the scalar kernel times an equatorial mean of projections. That mean has operator norm $1/2$, although each projection has norm one. Duality yields a $1/\sqrt2$ gain over scalar Talenti. [The proof](PROOF.md) derives the constants, gives two independent endpoint arguments and compares the literature as of 17 December 2026.

For $E'\le A E^3/\nu^3$, write $B$ for the threshold on $K_0 E_0/\nu^4$. The corresponding norm product constant is $2\sqrt B$. Dashes mean no directly compared pair.

| Source | $A$ | $B$ | Meaning |
|---|---:|---:|---|
| Ayala–Protas, arXiv:1605.05742 (10) | $27/(8\pi^4)$ | $16\pi^4/27$ | Periodic only; barrier conversion |
| Scalar Talenti on strain | $1/(1458\pi^4)$ | $2916\pi^4$ | Recalculated, strict |
| Miller 2020, arXiv:1909.09125, Props. 2.4, 2.6 | $1/(3456\pi^4)$ | $6912\pi^4$ | Whole space, strict |
| Miller–Sawyer 2023, arXiv:2111.12891 | — | — | Strain decomposition and projection |
| Miller, arXiv:2111.00040 | — | — | Geometric survey |
| Miller, arXiv:2407.02691 | — | — | Interaction model and conditional criteria |
| Zhang–Liu, 3 Dec 2026, arXiv:2612.05338 | — | $729\pi^2/16$ | Cauchy–Schwarz transfer only: $2\sqrt B=27\pi/2\approx42.41$ |
| Projected strain | $1/(11664\pi^4)$ | $23328\pi^4$ | Whole space, inclusive |

Relative to Miller's 2020 product criterion, the threshold increases by $\sqrt{27/8}\approx1.837117$, not $27/8$. The Fourier transfer does not compare all data in the respective spaces.

## Verification boundary

Lean checks eight results: projection algebra, four-node averaging, a cubic inequality, production algebra, scalar optimization, the positive-gap derivative barrier, their conditional composition and the rational gain. The composition **assumes** the two strain inequalities and derivative laws. Fourier inversion, continuous averaging, HLS duality, PDE identities, compactness, both endpoint arguments, continuation and the conditional rate are mathematical arguments, not Lean theorems. Python checks interval widths and numerical examples; it does not certify the PDE.

## Reproduce from the repository root

First check the distributed files before writing any new outputs. Use Python 3.10 (tested with 3.10.12), Git, elan with Lake, and a POSIX shell. The following uses a temporary directory outside the repository. The Mathlib revision is the one for Lean 4.35.0. Initial dependency downloads require network access.

```sh
set -eu
sha256sum -c SHA256SUMS
root=$PWD
work=$(mktemp -d)
python3 -m venv "$work/venv"
py="$work/venv/bin/python"
"$py" -m pip install numpy==2.2.6 mpmath==1.3.0
export OPENBLAS_NUM_THREADS=1
"$py" scripts/certify_ns3d.py > "$work/intervals.txt"
"$py" scripts/verify_kernel.py > "$work/kernel_verify.txt"
git clone --depth 1 --branch v4.35.0 https://github.com/leanprover-community/mathlib4.git "$work/mathlib"
(
  cd "$work/mathlib"
  test "$(git rev-parse HEAD)" = 56a005855ea17e0b0958f73ec801ae140b0a1679
  lake exe cache get
  lake env sh "$root/lean/check.sh" > "$work/lean_axioms.txt"
)
for report in intervals kernel_verify lean_axioms; do
  diff -u "outputs/$report.txt" "$work/$report.txt" || test "$?" = 1
done
```

With matching `lean` on `PATH` and Mathlib already on `LEAN_PATH`, `sh lean/check.sh` suffices. Run Python with assertions enabled. Inspect any differences: floating diagnostics can vary by platform, and the Lean banner identifies the build. Expect eight reports with exactly `[propext, Classical.choice, Quot.sound]` and successful script exits. The checksum manifest covers the distributed files, not regenerated platform-dependent text.
