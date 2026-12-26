# Complex Probabilities

A small Rust CLI that visualizes how complex-valued $L_1$-norm probabilities emerge when interpolating discrete stochastic transition matrices with fractional powers, rendering a 3D trajectory to `plot.svg`.

![Probability State Trajectory](plot.svg)

## Plot Legend

The generated 800×600 3D chart plots `P(A)` on the x-axis (`0.0..1.0`), `P(B)` on the y-axis (`0.0..1.0`), and the imaginary component of the second eigenbasis coordinate on the z-axis (`-0.2..0.2`):

- **Black lines** — reference coordinate axes from `(0, 0, 0)` to `(1, 0, 0)` and `(0, 1, 0)` on the $z = 0$ plane.
- **Red line** — real probability simplex where $P(A) + P(B) = 1$ (segment from `(1, 0, 0)` to `(0, 1, 0)` at $z = 0$, parallel to the oscillatory eigenvector $e_1 = [1, -1]^T$).
- **Green line** — stationary (asymptotic) eigenvector $e_0$ corresponding to eigenvalue $\lambda_0 = 1$, drawn from `(0, 0, 0)` to `(e0[0], e0[1], 0)` at $z = 0$.
- **Blue curve and numbered points** — continuous fractional-power trajectory for $k = 0, 1, \dots, \text{nth\_root} \times \text{cycles}$. Starting at $k = 0$ on the red simplex, each step of `nth_root` completes one discrete transition $M$ and returns to the $z = 0$ plane while spiraling inward toward $e_0$.

> **Note:** In the checked-in default `plot.svg` (161 points, `k = 0..=160`), the imaginary coordinate spans approximately `[-0.358, +0.143]`, so the deepest part of the first half-cycle extends past the hardcoded `-0.2..0.2` z-axis range.

## Theory & Math

Oscillations occur when a stochastic transition matrix has a negative eigenvalue. Extending discrete integer powers $M^t$ continuously to real $t \in \mathbb{R}_{\ge 0}$ raises negative eigenvalues to fractional powers, introducing complex-valued probabilities while keeping the total probability sum equal to $1$.

For any column-stochastic matrix, $\lambda_0 = 1$ is always an eigenvalue and every other eigenvalue satisfies $|\lambda| \le 1$. For a two-state system, both eigenvalues are real and lie in $[-1, 1]$, and the second eigenvalue is negative whenever $P(A|A) + P(B|B) < 1$, where $P(X|X)$ is each state's self-transition probability.

### Two-State Formulation

Given `a_self_transition` ($a = P(A|A)$) and `b_self_transition` ($b = P(B|B)$), `src/main.rs` constructs the column-stochastic transition matrix:

$$M = \begin{pmatrix} a & 1 - b \\ 1 - a & b \end{pmatrix}$$

Its eigenvalues are:

$$\lambda_0 = 1, \qquad \lambda_1 = a + b - 1$$

Its eigenvectors (with $e_0$ normalized so its components sum to $1$) are:

$$e_0 = \frac{1}{1 + e_{01}} \begin{pmatrix} 1 \\ e_{01} \end{pmatrix}, \quad e_{01} = \frac{\lambda_0 - M_{00}}{M_{01}} = \frac{1 - a}{1 - b}, \qquad e_1 = \begin{pmatrix} 1 \\ -1 \end{pmatrix}$$

With eigenvector matrix $E = \begin{pmatrix} e_0 & e_1 \end{pmatrix}$ and initial distribution $p_{\text{init}} = \begin{pmatrix} p_0 \\ 1 - p_0 \end{pmatrix}$, the state is transformed into the eigenbasis as:

$$\tilde{p}_{\text{init}} = E^{-1} p_{\text{init}}$$

For each fractional step $k \in \{0, 1, \dots, n \cdot c\}$ (where $n =$ `nth_root` and $c =$ `cycles`), the program evaluates the fractional power of $\lambda_1$ using the principal branch:

$$d_k = |\lambda_1|^{k/n} e^{i\theta_k}, \qquad \theta_k = \begin{cases} \dfrac{k\pi}{n} & \text{if } \lambda_1 < 0, \\ 0 & \text{if } \lambda_1 \ge 0, \end{cases}$$

and advances the state in the eigenbasis:

$$\tilde{p}_k = \begin{pmatrix} 1 & 0 \\ 0 & d_k \end{pmatrix} \tilde{p}_{\text{init}}$$

Finally, `src/main.rs` plots the tuple $(\operatorname{Re}(P_k(A)),\, \operatorname{Re}(P_k(B)),\, \operatorname{Im}(\tilde{p}_k[1]))$, where:

$$\begin{pmatrix} \operatorname{Re}(P_k(A)) \\ \operatorname{Re}(P_k(B)) \end{pmatrix} = E \begin{pmatrix} \operatorname{Re}(\tilde{p}_k[0]) \\ \operatorname{Re}(\tilde{p}_k[1]) \end{pmatrix}$$

Because $e_1 = [1, -1]^T$, the imaginary parts of the two states are equal and opposite ($\operatorname{Im}(P_k(A)) = +\operatorname{Im}(\tilde{p}_k[1])$ and $\operatorname{Im}(P_k(B)) = -\operatorname{Im}(\tilde{p}_k[1])$), so $P_k(A) + P_k(B) = 1$ continues to hold at every fractional step.

### Default Two-State Output

With the default arguments (`a = 0.5`, `b = 0.1`, `initial_state = 0.1`, `nth_root = 32`, `cycles = 5`), the program prints:

```text
Stochastic Matrix
  ┌         ┐
  │ 0.5 0.9 │
  │ 0.5 0.1 │
  └         ┘


Eigenvalues
  ┌      ┐
  │    1 │
  │ -0.4 │
  └      ┘


Eigenvectors
  ┌                     ┐
  │  0.6428571428571428 │
  │ 0.35714285714285715 │
  └                     ┘


  ┌    ┐
  │  1 │
  │ -1 │
  └    ┘
```

It then prints each trajectory step `k (p0, p1, im)` for `k = 0..=160` (starting at `(0.1, 0.9, 0.0)`, reaching `(0.86, 0.14, 0.0)` at `k = 32`, and approaching `e0` by `k = 160`) before writing `plot.svg`.

## Requirements

- [Rust and Cargo](https://www.rust-lang.org/tools/install) (edition 2021)
- Crates declared in `Cargo.toml` (all specified as `*`; pinned in `Cargo.lock`):
  - `clap` `3.2.6` (with `derive` feature)
  - `nalgebra` `0.31.0`
  - `plotters` `0.3.1`
- **Native build dependencies (`plotters`):** `plotters` `0.3.1` is used with default features, which pull in `font-kit` → `freetype-sys`, `expat-sys`, and `servo-fontconfig-sys` via `cmake` and `pkg-config`. On Linux, you typically need `cmake`, `pkg-config`, and development headers for FreeType, Fontconfig, and Expat installed to compile.

## Build & Run

```bash
cargo build --release
cargo run -- --help
```

Running the binary (via `cargo run` or `target/release/complex_probability`) prints the matrix, eigen-decomposition, and trajectory points to stdout and writes `plot.svg` in the current working directory.

### CLI Options

All options are parsed via `clap` (`#[derive(Parser)]`) in `src/main.rs`:

| Flag | Long Flag | Type | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `-a` | `--a-self-transition` | `f64` | `0.5` | Self-transition probability $P(A \mid A)$. |
| `-b` | `--b-self-transition` | `f64` | `0.1` | Self-transition probability $P(B \mid B)$. |
| `-i` | `--initial-state` | `f64` | `0.1` | Initial probability $P(A)$ (with $P(B) = 1 - P(A)$). |
| `-n` | `--nth-root` | `i32` | `32` | Number of fractional steps per discrete transition cycle. |
| `-c` | `--cycles` | `i32` | `5` | Number of full transition cycles to compute (`k = 0..=nth_root * cycles`). |
| `-h` | `--help` | — | — | Print help information generated by `clap`. |

## Usage Examples

Run with the default parameters and write `plot.svg`:

```bash
cargo run
```

Pure periodic oscillation ($\lambda_1 = -1$, constant amplitude without damping):

```bash
cargo run -- --a-self-transition 0.0 --b-self-transition 0.0 --initial-state 0.0 --nth-root 24 --cycles 2
```

Non-oscillatory monotonic decay ($\lambda_1 = 0.6 > 0$, stays on the $z = 0$ real simplex):

```bash
cargo run -- -a 0.8 -b 0.8 -i 0.1 -n 16 -c 4
```

## Known Edge Cases on `master`

- **`b_self_transition == 1.0` panics:** `m[(0, 1)] = 1.0 - b = 0.0`, causing division by zero when computing `e01 = (d[0] - m[(0, 0)]) / m[(0, 1)]` and failing the eigenvector residual assertion.
- **Fixed z-axis bounds (`-0.2..0.2`):** The chart does not auto-scale the imaginary axis, so larger imaginary excursions (including the default run at `im ≈ -0.358` and the `(0, 0, 0)` oscillation at `im = ±0.5`) extend beyond the axis limits.
- **Unvalidated CLI arguments:** `nth_root == 0` divides by zero (`NaN` trajectory), negative `nth_root`/`cycles` are not rejected, `nth_root * cycles + 1` uses unchecked `i32` arithmetic, and transition/initial-state values are not bounds-checked to `[0, 1]`.

## Project Structure

| Path | Description |
| :--- | :--- |
| `Cargo.toml` | Package manifest (`complex_probability`, edition 2021) and crate dependencies. |
| `Cargo.lock` | Resolved dependency versions (`clap 3.2.6`, `nalgebra 0.31.0`, `plotters 0.3.1`). |
| `src/main.rs` | CLI parsing, 2×2 eigen-decomposition, fractional-power trajectory, and SVG plotting. |
| `plot.svg` | Pre-generated 800×600 trajectory plot produced with the default CLI parameters. |
| `README.md` | Documentation and usage guide. |
