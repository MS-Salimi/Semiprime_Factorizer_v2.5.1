# Semiprime Factorizer (v2.5.1)
<p align="center">
  <a href="https://github.com/MS-Salimi/Semiprime_Factorizer_v2.5.1/releases/latest">
    <img src="https://img.shields.io/github/v/release/MS-Salimi/Semiprime_Factorizer_v2.5.1?style=flat-square&color=2563eb&label=Latest%20Release" alt="Latest Release">
  </a>
  <a href="https://github.com/MS-Salimi/Semiprime_Factorizer_v2.5.1/releases">
    <img src="https://img.shields.io/github/downloads/MS-Salimi/Semiprime_Factorizer_v2.5.1/total?style=flat-square&color=16a34a&label=Downloads" alt="Total Downloads">
  </a>
  <a href="https://github.com/MS-Salimi/Semiprime_Factorizer_v2.5.1/actions/workflows/build-windows-exe.yml">
    <img src="https://github.com/MS-Salimi/Semiprime_Factorizer_v2.5.1/actions/workflows/build-windows-exe.yml/badge.svg" alt="Build Semiprime Factorizer EXE">
  </a>
  <img src="https://img.shields.io/badge/Platform-Windows%20x64-0078D6?style=flat-square" alt="Windows x64">
  <img src="https://img.shields.io/badge/Built%20with-Rust%20%2B%20egui-dea584?style=flat-square&logo=rust&logoColor=white" alt="Rust + egui">
</p>

<p align="center">
  <a href="https://github.com/MS-Salimi/Semiprime_Factorizer_v2.5.1/releases/latest/download/Semiprime.Factorizer.exe">
    <img src="https://img.shields.io/badge/Download_Latest-Semiprime_Factorizer.exe-16a34a?style=for-the-badge&logo=github&logoColor=white" alt="Download Semiprime Factorizer.exe">
  </a>
</p>

A standalone, multi-threaded Windows x64 application developed in pure Rust by **MS_Salimi** (Build Date: **2026-12-28**). Given a composite semiprime $x = m \times n$ ($m \le n$) of arbitrary decimal length, **Semiprime Factorizer** progressively constrains both the valid digit lengths $(d_m, d_n)$ and the admissible base-10 digits at every positional column, then resolves the exact prime factors through a hybrid native-128-bit and arbitrary-precision computational pipeline.

---

## Executive Overview & Release Metadata

- **Executable Artifact:** `Semiprime Factorizer.exe`
- **Version:** `2.5.1` (`FileVersion: 2.5.1.0`)
- **Author / Maintainer:** `MS_Salimi`
- **Build Date:** `2026-12-28`
- **Runtime Dependencies:** None (statically linked CRT via `+crt-static`; pure-Rust dependencies with zero C/GMP toolchains)
- **Supported Input Range:** Arbitrary-precision decimal integers ($k \ge 1$); optimized for 1–38 digits in native 128-bit Montgomery arithmetic, balanced semiprimes up to **60–65 digits** via tuned parallel SIQS/MPQS, and **95+ digit** unbalanced or close-factor semiprimes via 5-tier parallel ECM and Fermat probing.

---

## What Changed in v2.5.1

Compared with earlier builds, release `2.5.1` introduces four major algorithmic and engineering upgrades:

1. **Five-Tier Lenstra ECM Schedule (`src/bigint_factor.rs`):** Expands the Suyama Montgomery projective-XZ elliptic curve engine from 3 tiers (84 curves, $B_1 \le 50{,}000$) to **5 progressive tiers** (up to 384 total curves reaching $B_1 = 250{,}000$, $B_2 = 1{,}100{,}000$). Cumulative discovery probability rises from ~15.5% to **~97.8% for 22-digit factors** and **~79.7% for 24-digit factors**, complemented by an interactive **Deep ECM (5 Tiers)** toggle in the desktop toolbar and a `--deep-ecm` CLI option.
2. **Extended 60–65 Digit Parallel SIQS/MPQS Tuning (`src/bigint_factor.rs`):** Adds dedicated factor-base and sieve-interval profiles for 59–61 (`FB=5,500`, `M=220,000`), 62–63 (`FB=7,500`, `M=280,000`), and 64–65+ digits (`FB=10,000`, `M=350,000`), alongside dynamic large-prime multipliers (`100×`–`128×`) that keep the smoothness ratio $u_{\text{eff}}$ near `5.50`–`5.65`.
3. **Adaptive Small-Prime Sieve Skipping:** Automatically omits ultra-small primes ($p < 32$ for $k \ge 40$, $p < 16$ for $k \ge 29$) from inner sieve array accumulation while compensating the log-threshold dynamically from the exact skipped primes in the factor base—cutting inner sieve memory writes nearly in half without sacrificing full trial-division accuracy.
4. **Zero-Allocation Limb-Level Trial Division (`digits_u32_rem_u64`):** Replaces per-prime `BigUint` remainder allocations in SIQS trial division with register-level `u128` modular reduction over little-endian `u32` limb slices, accelerating candidate testing by roughly 5×–10× on large factor bases.

---

## Codebase Architecture & Script Guide

Every source, build, resource, and CI file carries an English specification header documenting its purpose, internal structure, required inputs, and output.

### Build, Packaging & Automation Files
- **`Cargo.toml`** — Declares the `semiprime_factorizer` package (`v2.5.1`, author `MS_Salimi`), pins pure-Rust GUI (`eframe`/`egui_extras = 0.29.1`) and arbitrary-precision (`num-bigint`, `num-traits`, `num-integer`) crates, hooks `build.rs`, and configures fat-LTO stripped release builds.
- **`.cargo/config.toml`** — Applies `-C target-feature=+crt-static` on `x86_64-pc-windows-msvc` so the final binary carries zero runtime DLL dependencies.
- **`build.rs`** — Self-contained Rust build script that locates Windows SDK `rc.exe` (or GNU `windres`), compiles `assets/app.rc`, and passes the resulting resource object directly to the linker.
- **`assets/app.rc`**, **`assets/Prism_2rays_3D.ico`**, **`assets/window_icon_64x64.rgba`** — Windows resource script binding the 8-resolution 3D prism icon (`16×16` through `256×256`), PE `VERSIONINFO` fields (`MS_Salimi`, `2026-12-28`, `2.5.1`, `Semiprime Factorizer.exe`), and the raw `64×64` RGBA window-titlebar icon.
- **`.github/workflows/build-windows-exe.yml`** — GitHub Actions pipeline that installs stable Rust on `windows-latest`, activates MSVC `rc.exe`, executes `cargo test --release`, compiles the release binary, stages it as `dist/Semiprime Factorizer.exe`, prints verified Windows `VersionInfo` metadata, uploads the Actions artifact, and publishes the executable to GitHub Releases on `v*` tags.

### Rust Source Modules (`src/`)
- **`src/montgomery.rs`** — Native 128-bit arithmetic layer (active automatically for $1 \le k \le 38$): 128×128 → 256-bit widening multiplication, `Montgomery128` REDC reduction, Montgomery Miller-Rabin primality testing, and multi-threaded Montgomery Brent Pollard-Rho (`std::thread::scope`).
- **`src/bigint_factor.rs`** — Pure-Rust arbitrary-precision layer (active for $k \ge 39$ and SIQS escalations): `BigUint` Miller-Rabin, Fermat probing, parallel `BigUint` Pollard-Rho, 5-tier parallel Suyama Montgomery-XZ ECM (Stage 1 + sequential differential-addition Stage 2), and tuned parallel SIQS/MPQS with adaptive small-prime skipping, `digits_u32_rem_u64` trial division, and packed-`u64` $\mathrm{GF}(2)$ elimination.
- **`src/engine.rs`** — Orchestrates the 7-stage digit-constraint pipeline: unconstrained length enumeration, direct digit divisibility rules ($2,3,5,7$), perfect-square preconditions, mutual prime-interval tightening, unit-digit pair locking, universal tens-digit parity, $W_{30}$ mod-3/mod-9 digit-sum filtering, parallel Base-10 Hensel lifting (`u16` bitmasks), and dual-layer dispatch with live progress callbacks and `AtomicBool` cancellation.
- **`src/ui.rs`** — Responsive `eframe`/`egui` desktop frontend running factorization asynchronously on a background thread (`mpsc` event channel) with live spinner/timer, **Cancel / Stop** button, **Deep ECM (5 Tiers)** toggle, Light/Dark themes, CSV export, and three interactive tables.
- **`src/main.rs`** — Binary entry point launching the `eframe` window with the embedded `Prism_2rays_3D` icon or switching to formatted terminal output via `--cli` (with optional `--deep-ecm`).

---

## Generating `Semiprime Factorizer.exe` on GitHub

You can compile the Windows executable directly in the cloud without installing Rust or Visual Studio locally:

1. Create a **new empty repository** on GitHub (leave *README*, *.gitignore*, and *License* unchecked).
2. Extract the project archive locally and push the entire directory tree—including hidden folders `.cargo/` and `.github/`—to the `main` branch:
   ```bash
   git init
   git add .
   git commit -m "Initial commit: Semiprime Factorizer v2.5.1"
   git branch -M main
   git remote add origin https://github.com/<YOUR_USERNAME>/<YOUR_REPOSITORY>.git
   git push -u origin main
   ```
3. Navigate to the **Actions** tab and wait for **`Build Semiprime Factorizer EXE`** to finish with a green checkmark (all release unit tests run automatically before packaging).
4. Download **`Semiprime-Factorizer-v2.5.1-windows-x64`** from the **Artifacts** panel at the bottom of the workflow summary to obtain **`Semiprime Factorizer.exe`**.
5. For a permanent download link, publish a GitHub Release tagged **`v2.5.1`**; the workflow automatically compiles and attaches the executable to that Release's **Assets**.

---

## User Guide: Working with `Semiprime Factorizer.exe`

Double-click **`Semiprime Factorizer.exe`** on Windows 10 or Windows 11 (64-bit). Right-clicking the file and opening **Properties → Details** confirms `Product name: Semiprime Factorizer`, `Product version: 2.5.1`, `Company: MS_Salimi`, and `BuildDate: 2026-12-28`.

### Main Toolbar & Controls
- **Semiprime `x` Input:** Paste or type any positive integer (spaces, commas, and underscores are automatically stripped). Press **Enter** or click **Factorize (Full)** to begin.
- **Step-by-Step Mode:** Click **Start Step-by-Step**, then use **Next Step >** and **< Prev Step** to inspect each reduction stage sequentially from Stage 0 through Stage 6.
- **Deep ECM (5 Tiers) Checkbox:** By default, the engine runs 2 ECM tiers for $k \le 50$, 3 tiers for $51 \le k \le 65$ (reaching SIQS quickly on balanced inputs), and all 5 tiers for $k > 65$. Enable **Deep ECM (5 Tiers)** whenever you specifically suspect a 20–24 digit factor inside a 45–65 digit number.
- **Cancel / Stop:** Interrupts active multi-threaded ECM, Pollard-Rho, or SIQS workers immediately while keeping the window responsive.
- **Presets Bar:** Eight verified one-click test inputs spanning 5-digit `(2×4)` and `(3×3)`, 12-digit Hensel, 24-digit Montgomery Pollard-Rho, 32-digit and 42-digit SIQS, 95-digit Unbalanced (ECM), and 95-digit Close-Factor (Fermat).
- **Export CSV / Theme Toggle:** Exports the stage-by-stage table to an Excel-compatible UTF-8 BOM CSV file or toggles between Light Mode and Dark Mode.

### Interactive Tables & Inspector
- **Summary Cards:** Display validation status, prime factors $m \times n$, digit lengths ($k \to d_m, d_n$), and execution metrics (operations, runtime in milliseconds, active thread count).
- **Tab 1 — Stage-by-Stage Digit Reduction:** Tracks each mathematical rule, surviving $(d_m, d_n)$ pairs, allowed digit ranges for $m$ and $n$, remaining search space, reduction progress bar, and explanations. Selecting any row displays its full details alongside the unabbreviated exact factors in the bottom inspector panel.
- **Tab 2 — Digit-Length Cases $(d_m, d_n)$ & Bounds:** Enumerates all permitted and eliminated digit-length cases with tight numeric intervals $[m_{\min}, m_{\max}]$, $[n_{\min}, n_{\max}]$, per-place digit sets, and branch counts.
- **Tab 3 — Base-10 Hensel Lifting Trace:** Shows the column-by-column decimal multiplication proof from units ($10^0$) to the most significant digit, confirming `OK (mod 10^(j+1))` at every decimal place.

### Terminal Mode (`--cli`)

```powershell
# Standard CLI mode (auto ECM tiers)
& ".\Semiprime Factorizer.exe" --cli

# CLI mode with forced 5-tier Deep ECM
& ".\Semiprime Factorizer.exe" --cli --deep-ecm
```
