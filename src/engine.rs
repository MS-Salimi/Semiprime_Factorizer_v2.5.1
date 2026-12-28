// =============================================================================
// File:            src/engine.rs
// Purpose:         Unified dual-layer 7-stage semiprime factorization pipeline
//                  combining step-by-step digit-constraint propagation with:
//                  (A) Native 128-bit Fast Path (1..38 digits, zero BigInt
//                      overhead): Parallel Base-10 Hensel Lifting with u16
//                      bitmasks + Fermat + Parallel 128-bit Montgomery
//                      Pollard-Rho (+ SIQS escalation for hard 30..38d inputs).
//                  (B) Arbitrary-Precision BigUint Path (39..95+ digits):
//                      Exact BigUint digit rules & interval tightening + Fermat
//                      + Parallel BigUint Pollard-Rho + Parallel Suyama ECM +
//                      Parallel Multi-Polynomial Quadratic Sieve (SIQS/MPQS).
// Structure:       1. Shared mathematical constants (mod-10 inverses, unit
//                     pairs, 2-digit prime tens masks).
//                  2. Public report and live-progress event data structures
//                     (StageRecord, LengthCaseInfo, LiftingStep,
//                     FactorizationReport, ProgressUpdate).
//                  3. Digit-mask extraction and decimal formatting utilities
//                     supporting arbitrary-length BigUint numbers.
//                  4. Parallel Base-10 Hensel Lifting solver (std::thread::scope
//                     across the 4 valid unit-digit pairs).
//                  5. Main pipeline `factor_k_digit_semiprime` with cooperative
//                     cancellation (`Arc<AtomicBool>`) and live callbacks.
//                  6. Comprehensive unit test suite covering 1-digit to 95-digit
//                     semiprimes.
// Required Inputs: Arbitrary-precision `BigUint` integer x >= 4, worker thread
//                  count, `deep_ecm` mode toggle (auto vs. forced 5-tier ECM),
//                  atomic cancel flag, and a progress callback closure.
// Final Output:    `FactorizationReport` containing verified factors (m, n),
//                  digit lengths (d_m, d_n), stage-by-stage restriction table,
//                  candidate length bounds, Base-10 Hensel verification trace,
//                  and performance metrics.
// =============================================================================

use std::collections::BTreeMap;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::Instant;

use num_bigint::BigUint;
use num_integer::Integer;
use num_traits::{One, ToPrimitive, Zero};

use crate::bigint_factor::{
    fermat_factor_big, is_prime_big, parallel_ecm_big, parallel_pollard_rho_big,
    parallel_siqs_big,
};
use crate::montgomery::{
    is_prime_u128, isqrt_u128, mul_mod_u128, parallel_pollard_rho_mont128,
};

// =============================================================================
// Base-10 Mathematical Constants
// =============================================================================

/// Multiplicative inverse modulo 10 for digits coprime to 10: {1, 3, 7, 9}.
#[inline]
fn inv_mod10(d: u8) -> u8 {
    match d {
        1 => 1,
        3 => 7,
        7 => 3,
        9 => 9,
        _ => 0,
    }
}

/// Exact 4 ordered unit-digit pairs (m0, n0) satisfying m0 * n0 ≡ x0 (mod 10).
fn unit_pairs_for(x0: u8) -> &'static [(u8, u8)] {
    match x0 {
        1 => &[(1, 1), (3, 7), (7, 3), (9, 9)],
        3 => &[(1, 3), (3, 1), (7, 9), (9, 7)],
        7 => &[(1, 7), (7, 1), (3, 9), (9, 3)],
        9 => &[(1, 9), (9, 1), (3, 3), (7, 7)],
        _ => &[],
    }
}

/// Allowed tens digits (m1) for 2-digit primes grouped by units digit (mod-3 & mod-7 pruned).
fn allowed_m1_2digit(m0: u8) -> &'static [u8] {
    match m0 {
        1 => &[1, 3, 4, 6, 7],    // 11, 31, 41, 61, 71
        3 => &[1, 2, 4, 5, 7, 8], // 13, 23, 43, 53, 73, 83
        7 => &[1, 3, 4, 6, 9],    // 17, 37, 47, 67, 97
        9 => &[1, 2, 5, 7, 8],    // 19, 29, 59, 79, 89
        _ => &[],
    }
}

/// 10-bit digit bitmask for units digits coprime to 10: {1, 3, 7, 9}.
const COPRIME10_MASK: u16 = (1 << 1) | (1 << 3) | (1 << 7) | (1 << 9);

// =============================================================================
// Public Report & Live Progress Structures
// =============================================================================

/// Live progress snapshot streamed from the background worker thread to the GUI.
#[derive(Clone, Debug)]
pub struct ProgressUpdate {
    pub active_phase: String,
    pub detail: String,
    pub elapsed_ms: f64,
    pub threads_used: usize,
}

/// Single row in the Stage-by-Stage Digit Restriction table.
#[derive(Clone, Debug)]
pub struct StageRecord {
    pub step: usize,
    pub title: String,
    pub allowed_lengths: String,
    pub m_digit_ranges: String,
    pub n_digit_ranges: String,
    pub remaining_space: f64,
    pub reduction_pct: f64,
    pub explanation: String,
}

/// Detailed record for each candidate or eliminated digit-length pair (d_m, d_n).
#[derive(Clone, Debug)]
pub struct LengthCaseInfo {
    pub dm: usize,
    pub dn: usize,
    pub status: String, // "Allowed" | "Eliminated" | "Solution Found"
    pub m_lo: BigUint,
    pub m_hi: BigUint,
    pub n_lo: BigUint,
    pub n_hi: BigUint,
    /// Per-place allowed digit bitmasks (index 0 = units, index d-1 = MSD).
    pub m_masks: Vec<u16>,
    pub n_masks: Vec<u16>,
    pub branches_checked: u64,
    pub note: String,
}

/// Single decimal place in the Base-10 Hensel lifting verification table.
#[derive(Clone, Debug)]
pub struct LiftingStep {
    pub pos: usize,
    pub place_name: String,
    pub xj: u8,
    pub mj: u8,
    pub nj: u8,
    pub carry_out: u64,
    pub partial_m: String,
    pub partial_n: String,
    pub mod_check: String,
}

/// Final comprehensive report produced by `factor_k_digit_semiprime`.
#[derive(Clone, Debug)]
pub struct FactorizationReport {
    pub x: BigUint,
    pub k: usize,
    pub cancelled: bool,
    pub is_valid_semiprime: bool,
    pub status_message: String,
    pub m: Option<BigUint>,
    pub n: Option<BigUint>,
    pub dm: Option<usize>,
    pub dn: Option<usize>,
    pub arithmetic_layer: String,
    pub method_used: String,
    pub threads_used: usize,
    pub elapsed_ms: f64,
    pub total_branches: u64,
    pub initial_space: f64,
    pub stages: Vec<StageRecord>,
    pub length_cases: Vec<LengthCaseInfo>,
    pub lifting_trace: Vec<LiftingStep>,
}

// =============================================================================
// Digit-Mask & Formatting Utilities (Arbitrary Precision)
// =============================================================================

/// Formats a `BigUint` decimal string with thousands separators (e.g., 58,523).
pub fn format_big_commas(n: &BigUint) -> String {
    format_digits_commas(&n.to_str_radix(10))
}

/// Inserts commas every 3 digits into an ASCII decimal string.
pub fn format_digits_commas(s: &str) -> String {
    let bytes = s.as_bytes();
    let len = bytes.len();
    let mut out = String::with_capacity(len + len / 3);
    for (i, &b) in bytes.iter().enumerate() {
        if i > 0 && (len - i) % 3 == 0 {
            out.push(',');
        }
        out.push(b as char);
    }
    out
}

/// Formats compactly if a BigUint is very long (e.g. > 26 digits) for tight table cells.
pub fn format_big_compact(n: &BigUint, max_digits: usize) -> String {
    let s = n.to_str_radix(10);
    if s.len() <= max_digits {
        format_digits_commas(&s)
    } else {
        format!("{}...{} ({}d)", &s[..8], &s[s.len() - 6..], s.len())
    }
}

/// Formats search-space magnitudes (commas below 10^12, scientific notation above).
pub fn format_space(val: f64) -> String {
    if !val.is_finite() || val < 0.0 {
        return "—".to_string();
    }
    if val < 1e12 {
        format_digits_commas(&(val.round() as u128).to_string())
    } else {
        let exp = val.log10().floor() as i32;
        let mant = val / 10f64.powi(exp);
        format!("{:.2} × 10^{}", mant, exp)
    }
}

fn calc_reduction(initial: f64, current: f64) -> f64 {
    if !initial.is_finite() || initial <= 0.0 || current >= initial {
        0.0
    } else {
        100.0 * (1.0 - (current / initial))
    }
}

fn place_value_name(pos: usize) -> String {
    match pos {
        0 => "Units (10^0)".to_string(),
        1 => "Tens (10^1)".to_string(),
        2 => "Hundreds (10^2)".to_string(),
        3 => "Thousands (10^3)".to_string(),
        4 => "Ten-Thousands (10^4)".to_string(),
        5 => "Hundred-Thousands (10^5)".to_string(),
        6 => "Millions (10^6)".to_string(),
        _ => format!("Place 10^{}", pos),
    }
}

/// Sum of base-10 digits of a decimal string.
fn digit_sum_str(s: &str) -> u64 {
    s.bytes().map(|b| (b - b'0') as u64).sum()
}

/// Digit-based divisibility rule for 7 (alternating sum of 3-digit blocks from right).
fn divisible_by_7_str(s: &str) -> bool {
    let bytes = s.as_bytes();
    let mut alt_sum: i64 = 0;
    let mut sign: i64 = 1;
    let mut end = bytes.len();
    while end > 0 {
        let start = end.saturating_sub(3);
        let mut block: i64 = 0;
        for &b in &bytes[start..end] {
            block = block * 10 + (b - b'0') as i64;
        }
        alt_sum += sign * block;
        sign = -sign;
        end = start;
    }
    (alt_sum % 7) == 0
}

/// Extracts per-place allowed 10-bit digit masks (index 0 = units, index d-1 = MSD)
/// for all `num_digits`-digit integers in `[lo, hi]`.
pub fn digit_masks_from_big_interval(lo: &BigUint, hi: &BigUint, num_digits: usize) -> Vec<u16> {
    if lo > hi || num_digits == 0 {
        return vec![0u16; num_digits.max(1)];
    }
    let s_lo_raw = lo.to_str_radix(10);
    let s_hi_raw = hi.to_str_radix(10);
    let s_lo = format!("{:0>width$}", s_lo_raw, width = num_digits);
    let s_hi = format!("{:0>width$}", s_hi_raw, width = num_digits);
    let b_lo = s_lo.as_bytes();
    let b_hi = s_hi.as_bytes();

    let mut masks_msd_first = Vec::with_capacity(num_digits);
    let mut same_prefix = true;
    for i in 0..num_digits {
        let d_lo = b_lo[i] - b'0';
        let d_hi = b_hi[i] - b'0';
        if same_prefix {
            if d_lo == d_hi {
                masks_msd_first.push(1u16 << d_lo);
            } else {
                let mut m = 0u16;
                for d in d_lo..=d_hi {
                    m |= 1u16 << d;
                }
                masks_msd_first.push(m);
                same_prefix = false;
            }
        } else {
            masks_msd_first.push(0x03FF);
        }
    }
    masks_msd_first.reverse();
    masks_msd_first
}

/// Formats a 10-bit digit mask as a compact mathematical set string.
pub fn format_digit_mask(mask: u16) -> String {
    let mut digits: Vec<u8> = Vec::with_capacity(10);
    for d in 0..10u8 {
        if (mask & (1u16 << d)) != 0 {
            digits.push(d);
        }
    }
    if digits.is_empty() {
        return "∅".to_string();
    }
    if digits.len() == 1 {
        return format!("{{{}}}", digits[0]);
    }
    if digits.windows(2).all(|w| w[1] == w[0] + 1) && digits.len() >= 4 {
        return format!("{{{}..{}}}", digits[0], digits[digits.len() - 1]);
    }
    format!(
        "{{{}}}",
        digits.iter().map(|d| d.to_string()).collect::<Vec<_>>().join(",")
    )
}

/// Formats per-place masks from MSD down to units; summarizes middle unconstrained
/// runs cleanly when `d > 8` so 48-digit or 86-digit numbers stay readable in tables.
pub fn format_number_masks(masks_units_first: &[u16], var_name: &str) -> String {
    let d = masks_units_first.len();
    if d == 0 {
        return "—".to_string();
    }
    if d <= 8 {
        let mut parts = Vec::with_capacity(d);
        for pos in (0..d).rev() {
            parts.push(format!("{}{} ∈ {}", var_name, pos, format_digit_mask(masks_units_first[pos])));
        }
        return parts.join(" | ");
    }
    // For large numbers (d > 8), show top 3 most-significant places + summarized middle + units.
    let mut parts = Vec::new();
    for pos in ((d - 3)..d).rev() {
        parts.push(format!("{}{} ∈ {}", var_name, pos, format_digit_mask(masks_units_first[pos])));
    }
    let all_mid_full = (1..(d - 3)).all(|p| masks_units_first[p] == 0x03FF);
    if all_mid_full {
        parts.push(format!("{}{}..{} ∈ {{0..9}}", var_name, d - 4, 1));
    } else {
        let fixed_mid = (1..(d - 3)).filter(|&p| masks_units_first[p].count_ones() == 1).count();
        parts.push(format!(
            "{}{}..{} ({} locked)",
            var_name,
            d - 4,
            1,
            fixed_mid
        ));
    }
    parts.push(format!("{}0 ∈ {}", var_name, format_digit_mask(masks_units_first[0])));
    parts.join(" | ")
}

/// Aggregates allowed digit masks across surviving (d_m, d_n) cases (compact when > 3 lengths).
fn format_aggregated_cases(cases: &[LengthCaseInfo], for_m: bool) -> String {
    let mut grouped: BTreeMap<usize, Vec<u16>> = BTreeMap::new();
    for c in cases {
        if c.status == "Eliminated" {
            continue;
        }
        let masks = if for_m { &c.m_masks } else { &c.n_masks };
        let d = masks.len();
        if d == 0 {
            continue;
        }
        let entry = grouped.entry(d).or_insert_with(|| vec![0u16; d]);
        for (pos, &mask) in masks.iter().enumerate() {
            entry[pos] |= mask;
        }
    }
    if grouped.is_empty() {
        return "—".to_string();
    }
    let var_name = if for_m { "m" } else { "n" };
    if grouped.len() <= 3 {
        grouped
            .iter()
            .map(|(d, masks)| format!("[{}d]: {}", d, format_number_masks(masks, var_name)))
            .collect::<Vec<_>>()
            .join("  ||  ")
    } else {
        let min_d = *grouped.keys().next().unwrap();
        let max_d = *grouped.keys().next_back().unwrap();
        let first_s = format_number_masks(&grouped[&min_d], var_name);
        let last_s = format_number_masks(&grouped[&max_d], var_name);
        format!(
            "{} lengths [{}d..{}d]  |  Smallest [{}d]: {}  |  Largest [{}d]: {}",
            grouped.len(),
            min_d,
            max_d,
            min_d,
            first_s,
            max_d,
            last_s
        )
    }
}

fn next_prime_ge_u128(mut n: u128) -> Option<u128> {
    if n <= 2 {
        return Some(2);
    }
    if (n & 1) == 0 {
        n = n.checked_add(1)?;
    }
    while !is_prime_u128(n) {
        n = n.checked_add(2)?;
    }
    Some(n)
}

fn prev_prime_le_u128(mut n: u128) -> u128 {
    if n < 2 {
        return 0;
    }
    if n == 2 {
        return 2;
    }
    if (n & 1) == 0 {
        n -= 1;
    }
    while n >= 3 && !is_prime_u128(n) {
        n -= 2;
    }
    if n >= 2 { n } else { 0 }
}

/// Returns tight lower/upper numeric bounds for `d`-digit primes (exact primes for `d <= 9`,
/// exact coprime-to-10 bounds `10^(d-1)+1 .. 10^d-1` for `d >= 10` for instant Stage 2 execution).
fn digit_prime_bounds_big(d: usize) -> (BigUint, BigUint) {
    if d == 1 {
        return (BigUint::from(2u32), BigUint::from(7u32));
    }
    let ten = BigUint::from(10u32);
    let lo_raw = ten.pow((d - 1) as u32);
    let hi_raw = ten.pow(d as u32) - BigUint::one();
    if d <= 9 {
        let lo_u = next_prime_ge_u128(lo_raw.to_u128().unwrap()).unwrap();
        let hi_u = prev_prime_le_u128(hi_raw.to_u128().unwrap());
        (BigUint::from(lo_u), BigUint::from(hi_u))
    } else {
        (lo_raw + BigUint::one(), hi_raw)
    }
}

/// Reconstructs the exact column-by-column Base-10 Hensel lifting verification trace
/// for arbitrary-length `BigUint` factors `m` and `n`.
fn build_hensel_trace_big(x: &BigUint, m: &BigUint, n: &BigUint) -> Vec<LiftingStep> {
    let sx = x.to_str_radix(10);
    let sm = m.to_str_radix(10);
    let sn = n.to_str_radix(10);
    let k = sx.len();
    let dm = sm.len();
    let dn = sn.len();
    let steps_count = k.max(dn);

    let to_rev_digits = |s: &str, len: usize| -> Vec<u8> {
        let mut v = vec![0u8; len];
        for (i, b) in s.bytes().rev().enumerate() {
            if i < len {
                v[i] = b - b'0';
            }
        }
        v
    };

    let x_d = to_rev_digits(&sx, steps_count);
    let m_d = to_rev_digits(&sm, steps_count);
    let n_d = to_rev_digits(&sn, steps_count);

    let mut trace = Vec::with_capacity(steps_count);
    let mut carry_in: u64 = 0;

    for j in 0..steps_count {
        let xj = x_d[j];
        let mj = if j < dm { m_d[j] } else { 0 };
        let nj = if j < dn { n_d[j] } else { 0 };

        let mut col_sum: u64 = carry_in;
        for a in 0..=j {
            col_sum += (m_d[a] as u64) * (n_d[j - a] as u64);
        }
        let digit_out = (col_sum % 10) as u8;
        let carry_out = col_sum / 10;
        carry_in = carry_out;

        // Extract suffix strings for partial M and partial N (mod 10^(j+1)) cleanly.
        let pm_str = {
            let take = (j + 1).min(dm);
            let slice = &sm[dm - take..];
            let trimmed = slice.trim_start_matches('0');
            if trimmed.is_empty() {
                "0".to_string()
            } else if trimmed.len() <= 24 {
                format_digits_commas(trimmed)
            } else {
                format!("...{} ({}d)", &trimmed[trimmed.len() - 12..], trimmed.len())
            }
        };
        let pn_str = {
            let take = (j + 1).min(dn);
            let slice = &sn[dn - take..];
            let trimmed = slice.trim_start_matches('0');
            if trimmed.is_empty() {
                "0".to_string()
            } else if trimmed.len() <= 24 {
                format_digits_commas(trimmed)
            } else {
                format!("...{} ({}d)", &trimmed[trimmed.len() - 12..], trimmed.len())
            }
        };

        let ok = digit_out == xj;
        trace.push(LiftingStep {
            pos: j,
            place_name: place_value_name(j),
            xj,
            mj,
            nj,
            carry_out,
            partial_m: pm_str,
            partial_n: pn_str,
            mod_check: if ok {
                format!("OK (mod 10^{})", j + 1)
            } else {
                "Mismatch".to_string()
            },
        });
    }
    trace
}

// =============================================================================
// Parallel Multi-Threaded Base-10 Hensel Lifting Solver (Native u128 Fast Path)
// =============================================================================

struct HenselWorkerCtx<'a> {
    x: u128,
    dm: usize,
    dn: usize,
    m_lo: u128,
    m_hi: u128,
    n_lo: u128,
    n_hi: u128,
    m_masks: &'a [u16],
    n_masks: &'a [u16],
    pow10: &'a [u128],
    sx_mod9: u64,
    max_branches: u64,
    local_branches: u64,
    hit_limit: bool,
    found_flag: &'a AtomicBool,
    cancel_flag: &'a AtomicBool,
}

impl<'a> HenselWorkerCtx<'a> {
    #[inline]
    fn base_diff_digit(&self, j: usize, m_part: u128, n_part: u128) -> i32 {
        let p10 = self.pow10[j];
        let p10_next = self.pow10[j + 1];
        let prod_mod = mul_mod_u128(m_part, n_part, p10_next);
        let x_mod = self.x % p10_next;
        let rem_mod = if x_mod >= prod_mod {
            x_mod - prod_mod
        } else {
            p10_next - (prod_mod - x_mod)
        };
        (rem_mod / p10) as i32
    }

    fn lift_remaining_n(&self, m_cand: u128, mut n_cand: u128, inv_m0: i32, start_pos: usize) -> Option<u128> {
        for t in start_pos..self.dn {
            let d_t = self.base_diff_digit(t, m_cand, n_cand);
            let nt = ((d_t * inv_m0) % 10) as u8;
            if (self.n_masks[t] & (1u16 << nt)) == 0 {
                return None;
            }
            n_cand = n_cand.checked_add((nt as u128).checked_mul(self.pow10[t])?)?;
        }
        if n_cand < self.n_lo || n_cand > self.n_hi {
            return None;
        }
        if m_cand.checked_mul(n_cand) == Some(self.x) {
            let sm = digit_sum_u128(m_cand);
            let sn = digit_sum_u128(n_cand);
            if ((sm * sn) % 9) == self.sx_mod9 {
                return Some(n_cand);
            }
        }
        None
    }

    fn dfs(
        &mut self,
        j: usize,
        m_part: u128,
        n_part: u128,
        n0: i32,
        inv_m0: i32,
        sum_m_mod3: u8,
    ) -> Option<(u128, u128)> {
        if self.hit_limit {
            return None;
        }
        if (self.local_branches & 1023) == 0
            && (self.found_flag.load(Ordering::Relaxed) || self.cancel_flag.load(Ordering::Relaxed))
        {
            return None;
        }

        let p10_j = self.pow10[j];
        let base_d = self.base_diff_digit(j, m_part, n_part);
        let m_mask_j = self.m_masks[j];
        let n_mask_j = self.n_masks[j];

        if j == self.dm - 1 {
            for mj in 0..10u8 {
                if (m_mask_j & (1u16 << mj)) == 0 {
                    continue;
                }
                if (sum_m_mod3 + mj) % 3 == 0 {
                    continue;
                }
                let m_cand = m_part + (mj as u128) * p10_j;
                if m_cand < self.m_lo || m_cand > self.m_hi || (m_cand % 7) == 0 {
                    continue;
                }
                self.local_branches += 1;
                if self.local_branches > self.max_branches {
                    self.hit_limit = true;
                    return None;
                }

                let nj = ((base_d - (mj as i32) * n0).rem_euclid(10) * inv_m0) % 10;
                if (n_mask_j & (1u16 << nj)) == 0 {
                    continue;
                }
                let n_next = n_part + (nj as u128) * p10_j;
                if self.dn == self.dm {
                    if n_next >= self.n_lo
                        && n_next <= self.n_hi
                        && m_cand.checked_mul(n_next) == Some(self.x)
                    {
                        return Some((m_cand, n_next));
                    }
                } else if let Some(n_full) = self.lift_remaining_n(m_cand, n_next, inv_m0, j + 1) {
                    return Some((m_cand, n_full));
                }
            }
            return None;
        }

        for mj in 0..10u8 {
            if (m_mask_j & (1u16 << mj)) == 0 {
                continue;
            }
            let nj = ((base_d - (mj as i32) * n0).rem_euclid(10) * inv_m0) % 10;
            if (n_mask_j & (1u16 << nj)) == 0 {
                continue;
            }
            let next_m = m_part + (mj as u128) * p10_j;
            let next_n = n_part + (nj as u128) * p10_j;
            if let Some(ans) = self.dfs(j + 1, next_m, next_n, n0, inv_m0, (sum_m_mod3 + mj) % 3) {
                return Some(ans);
            }
            if self.hit_limit {
                return None;
            }
        }
        None
    }
}

#[inline]
fn digit_sum_u128(mut n: u128) -> u64 {
    let mut s = 0u64;
    while n > 0 {
        s += (n % 10) as u64;
        n /= 10;
    }
    s
}

/// Executes Base-10 Hensel lifting across the 4 valid unit-digit pairs `(m0, n0)`
/// concurrently using `std::thread::scope` (up to 4 threads in parallel).
fn parallel_hensel_solve_u128(
    x: u128,
    case: &LengthCaseInfo,
    max_branches_per_pair: u64,
    num_threads: usize,
    cancel_flag: &Arc<AtomicBool>,
) -> (Option<u128>, Option<u128>, u64, bool) {
    let x0 = (x % 10) as u8;
    let pairs = unit_pairs_for(x0);
    if pairs.is_empty() {
        return (None, None, 0, false);
    }

    let max_pos = case.dm.max(case.dn);
    if max_pos > 38 {
        return (None, None, 0, true);
    }

    let m_lo = match case.m_lo.to_u128() {
        Some(v) => v,
        None => return (None, None, 0, true),
    };
    let m_hi = match case.m_hi.to_u128() {
        Some(v) => v,
        None => return (None, None, 0, true),
    };
    let n_lo = match case.n_lo.to_u128() {
        Some(v) => v,
        None => return (None, None, 0, true),
    };
    let n_hi = match case.n_hi.to_u128() {
        Some(v) => v,
        None => return (None, None, 0, true),
    };

    let mut pow10 = Vec::with_capacity(max_pos + 1);
    let mut p = 1u128;
    for i in 0..=max_pos {
        pow10.push(p);
        if i < max_pos {
            p *= 10;
        }
    }

    let sx_mod9 = digit_sum_u128(x) % 9;
    let found_flag = AtomicBool::new(false);
    let hit_any_limit = AtomicBool::new(false);
    let total_branches = AtomicU64::new(0);
    let result_slot: Mutex<Option<(u128, u128)>> = Mutex::new(None);

    let active_pairs: Vec<(u8, u8)> = pairs
        .iter()
        .copied()
        .filter(|&(m0, n0)| {
            (case.m_masks[0] & (1u16 << m0)) != 0 && (case.n_masks[0] & (1u16 << n0)) != 0
        })
        .collect();

    // Only spawn threads when dm >= 4 (for 2d/3d sequential takes microseconds!).
    let use_parallel = case.dm >= 4 && num_threads > 1 && active_pairs.len() > 1;

    let run_single_pair = |m0: u8, n0: u8| {
        if found_flag.load(Ordering::Relaxed) || cancel_flag.load(Ordering::Relaxed) {
            return;
        }
        let inv_m0 = inv_mod10(m0) as i32;
        let mut ctx = HenselWorkerCtx {
            x,
            dm: case.dm,
            dn: case.dn,
            m_lo,
            m_hi,
            n_lo,
            n_hi,
            m_masks: &case.m_masks,
            n_masks: &case.n_masks,
            pow10: &pow10,
            sx_mod9,
            max_branches: max_branches_per_pair,
            local_branches: 0,
            hit_limit: false,
            found_flag: &found_flag,
            cancel_flag,
        };

        let found = if case.dm == 2 {
            let mut ans = None;
            for &m1 in allowed_m1_2digit(m0) {
                if (case.m_masks[1] & (1u16 << m1)) == 0 {
                    continue;
                }
                let m_cand = (10 * m1 + m0) as u128;
                if m_cand < m_lo || m_cand > m_hi {
                    continue;
                }
                ctx.local_branches += 1;
                if let Some(n_full) = ctx.lift_remaining_n(m_cand, n0 as u128, inv_m0, 1) {
                    ans = Some((m_cand, n_full));
                    break;
                }
            }
            ans
        } else {
            ctx.dfs(1, m0 as u128, n0 as u128, n0 as i32, inv_m0, m0 % 3)
        };

        total_branches.fetch_add(ctx.local_branches, Ordering::Relaxed);
        if ctx.hit_limit {
            hit_any_limit.store(true, Ordering::Relaxed);
        }
        if let Some((mf, nf)) = found {
            if let Ok(mut guard) = result_slot.lock() {
                if guard.is_none() {
                    *guard = Some((mf, nf));
                }
            }
            found_flag.store(true, Ordering::Release);
        }
    };

    if use_parallel {
        thread::scope(|scope| {
            for &(m0, n0) in &active_pairs {
                let runner = &run_single_pair;
                scope.spawn(move || runner(m0, n0));
            }
        });
    } else {
        for &(m0, n0) in &active_pairs {
            run_single_pair(m0, n0);
            if found_flag.load(Ordering::Relaxed) {
                break;
            }
        }
    }

    let br = total_branches.load(Ordering::Relaxed);
    let limited = hit_any_limit.load(Ordering::Relaxed);
    match result_slot.into_inner().unwrap_or(None) {
        Some((mf, nf)) => (Some(mf), Some(nf), br, false),
        None => (None, None, br, limited),
    }
}

/// Fast native u128 Fermat probe for factors close to sqrt(x).
fn fermat_factor_u128(x: u128, max_steps: usize, cancel: &AtomicBool) -> Option<(u128, u128)> {
    if (x & 1) == 0 {
        return Some((2, x / 2));
    }
    let mut a = isqrt_u128(x);
    if a.checked_mul(a).map_or(false, |sq| sq < x) {
        a = a.checked_add(1)?;
    }
    for step in 0..max_steps {
        if (step & 511) == 0 && cancel.load(Ordering::Relaxed) {
            return None;
        }
        let a2 = a.checked_mul(a)?;
        let b2 = a2 - x;
        let b = isqrt_u128(b2);
        if b * b == b2 {
            let m = a - b;
            let n = a + b;
            if m > 1 {
                return Some(if m <= n { (m, n) } else { (n, m) });
            }
        }
        a = a.checked_add(1)?;
    }
    None
}

// =============================================================================
// Main Dual-Layer 7-Stage Pipeline (1 to 95+ Digits)
// =============================================================================

/// Detects logical CPU cores available for parallel workers.
pub fn detected_thread_count() -> usize {
    thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(4)
}

/// Executes the complete dual-layer factorization pipeline with live progress
/// updates and cooperative cancellation.
pub fn factor_k_digit_semiprime<F>(
    x: BigUint,
    num_threads: usize,
    deep_ecm: bool,
    cancel_flag: &Arc<AtomicBool>,
    on_progress: &F,
) -> FactorizationReport
where
    F: Fn(ProgressUpdate) + Sync,
{
    let t_start = Instant::now();
    let threads = num_threads.max(1);
    let x_u128 = x.to_u128();
    let layer_label = if x_u128.is_some() {
        "Layer 1: Native u128 + 128-bit Montgomery (Zero BigInt)"
    } else {
        "Layer 2: Arbitrary-Precision BigUint (ECM + Parallel SIQS)"
    };

    let emit = |phase: &str, detail: String| {
        on_progress(ProgressUpdate {
            active_phase: phase.to_string(),
            detail,
            elapsed_ms: t_start.elapsed().as_secs_f64() * 1000.0,
            threads_used: threads,
        });
    };

    let four = BigUint::from(4u32);
    if x < four {
        return FactorizationReport {
            x: x.clone(),
            k: x.to_str_radix(10).len(),
            cancelled: false,
            is_valid_semiprime: false,
            status_message: "Input must be an integer >= 4 (the smallest semiprime is 4 = 2 × 2)."
                .to_string(),
            m: None,
            n: None,
            dm: None,
            dn: None,
            arithmetic_layer: layer_label.to_string(),
            method_used: "Input Validation".to_string(),
            threads_used: threads,
            elapsed_ms: t_start.elapsed().as_secs_f64() * 1000.0,
            total_branches: 0,
            initial_space: 0.0,
            stages: Vec::new(),
            length_cases: Vec::new(),
            lifting_trace: Vec::new(),
        };
    }

    let s_x = x.to_str_radix(10);
    let k = s_x.len();
    let x_bytes = s_x.as_bytes();
    let x0 = x_bytes[k - 1] - b'0';
    let x1 = if k >= 2 { x_bytes[k - 2] - b'0' } else { 0 };
    let x_msd = x_bytes[0] - b'0';
    let sx = digit_sum_str(&s_x);
    let r = x.sqrt();

    let mut stages: Vec<StageRecord> = Vec::new();
    let mut length_cases: Vec<LengthCaseInfo> = Vec::new();

    emit("Primality Check", format!("Running Miller-Rabin on {}-digit input...", k));

    let x_is_prime = match x_u128 {
        Some(v) => is_prime_u128(v),
        None => is_prime_big(&x),
    };
    if x_is_prime {
        return FactorizationReport {
            x: x.clone(),
            k,
            cancelled: false,
            is_valid_semiprime: false,
            status_message: format!(
                "Input {} ({} digits) is itself prime and therefore not a semiprime.",
                format_big_compact(&x, 30),
                k
            ),
            m: None,
            n: None,
            dm: None,
            dn: None,
            arithmetic_layer: layer_label.to_string(),
            method_used: "Montgomery / BigUint Miller-Rabin Primality Test".to_string(),
            threads_used: threads,
            elapsed_ms: t_start.elapsed().as_secs_f64() * 1000.0,
            total_branches: 0,
            initial_space: 0.0,
            stages,
            length_cases,
            lifting_trace: Vec::new(),
        };
    }

    // -------------------------------------------------------------------------
    // Stage 0: Unconstrained Initial Space
    // -------------------------------------------------------------------------
    let mut raw_len_pairs: Vec<(usize, usize)> = Vec::new();
    let max_dm_raw = (k + 1) / 2;
    for dm in 1..=max_dm_raw {
        for total_d in [k, k + 1] {
            if total_d > dm {
                let dn = total_d - dm;
                if dn >= dm && !raw_len_pairs.contains(&(dm, dn)) {
                    raw_len_pairs.push((dm, dn));
                }
            }
        }
    }
    raw_len_pairs.sort_unstable();

    let mut initial_space: f64 = 0.0;
    for &(dm, dn) in &raw_len_pairs {
        let cnt_m = 9.0 * 10f64.powi((dm - 1) as i32);
        let cnt_n = 9.0 * 10f64.powi((dn - 1) as i32);
        initial_space += cnt_m * cnt_n;
    }

    let raw_len_str = if raw_len_pairs.len() <= 8 {
        raw_len_pairs
            .iter()
            .map(|(dm, dn)| format!("({},{})", dm, dn))
            .collect::<Vec<_>>()
            .join(", ")
    } else {
        format!(
            "{} pairs: ({},{}) .. ({},{})",
            raw_len_pairs.len(),
            raw_len_pairs[0].0,
            raw_len_pairs[0].1,
            raw_len_pairs.last().unwrap().0,
            raw_len_pairs.last().unwrap().1
        )
    };
    let min_dn_raw = raw_len_pairs.iter().map(|&(_, dn)| dn).min().unwrap_or(1);

    stages.push(StageRecord {
        step: 0,
        title: "Unconstrained Initial Space".to_string(),
        allowed_lengths: raw_len_str,
        m_digit_ranges: format!("MSD ∈ {{1..9}} | Other ∈ {{0..9}} (length 1..{})", max_dm_raw),
        n_digit_ranges: format!("MSD ∈ {{1..9}} | Other ∈ {{0..9}} (length {}..{})", min_dn_raw, k),
        remaining_space: initial_space,
        reduction_pct: 0.0,
        explanation: format!(
            "Input has k = {} digits (MSD={}, x1={}, x0={}, S(x)={}). Active engine: {}. Baseline constraint: d_m + d_n ∈ {{{}, {}}} with d_m <= d_n.",
            k, x_msd, x1, x0, sx, layer_label, k, k + 1
        ),
    });

    // -------------------------------------------------------------------------
    // Stage 1: Direct Single-Digit Prime Factor Rules (m ∈ {2, 3, 5, 7})
    // -------------------------------------------------------------------------
    let small_match: Option<(u32, String, String)> = if (x0 % 2) == 0 {
        let n_cand = &x / BigUint::from(2u32);
        let dn_exact = if x_msd < 2 { k - 1 } else { k };
        let n0_hint = if n_cand > BigUint::from(5u32) {
            match x0 {
                2 => "n0=1".to_string(),
                4 => "n0=7".to_string(),
                6 => "n0=3".to_string(),
                8 => "n0=9".to_string(),
                _ => format!("n0={}", &n_cand % &BigUint::from(10u32)),
            }
        } else {
            format!("n0={}", n_cand)
        };
        Some((
            2,
            "Even units digit (x0 ∈ {0,2,4,6,8})".to_string(),
            format!("Locked m=2 -> {} and d_n={}", n0_hint, dn_exact),
        ))
    } else if (sx % 3) == 0 {
        let n_cand = &x / BigUint::from(3u32);
        let dn_exact = if x_msd < 3 { k - 1 } else { k };
        let n0_hint = if n_cand > BigUint::from(5u32) {
            format!("n0=(7*x0) mod 10 = {}", (7 * x0) % 10)
        } else {
            format!("n0={}", n_cand)
        };
        Some((
            3,
            format!("Digit sum divisible by 3 (S(x)={})", sx),
            format!("Locked m=3 -> {} and d_n={}", n0_hint, dn_exact),
        ))
    } else if x0 == 5 {
        let n_cand = &x / BigUint::from(5u32);
        let dn_exact = if x_msd < 5 { k - 1 } else { k };
        let n0_hint = if n_cand > BigUint::from(5u32) {
            let mapped = match x1 % 5 {
                0 => "1",
                1 => "3",
                3 => "7",
                4 => "9",
                _ => "?",
            };
            format!("n0={} (from x1 mod 5 = {})", mapped, x1 % 5)
        } else {
            format!("n0={}", n_cand)
        };
        Some((
            5,
            "Units digit equals 5 (x0 = 5)".to_string(),
            format!("Locked m=5 -> {} and d_n={}", n0_hint, dn_exact),
        ))
    } else if divisible_by_7_str(&s_x) {
        let n_cand = &x / BigUint::from(7u32);
        let dn_exact = if x_msd < 7 { k - 1 } else { k };
        let n0_hint = if n_cand > BigUint::from(7u32) {
            format!("n0=(3*x0) mod 10 = {}", (3 * x0) % 10)
        } else {
            format!("n0={}", n_cand)
        };
        Some((
            7,
            "Alternating 3-digit block sum divisible by 7".to_string(),
            format!("Locked m=7 -> {} and d_n={}", n0_hint, dn_exact),
        ))
    } else {
        None
    };

    if let Some((m_u32, rule_desc, detail_desc)) = small_match {
        let m_val = BigUint::from(m_u32);
        let n_val = &x / &m_val;
        let dm_val = 1;
        let dn_val = n_val.to_str_radix(10).len();
        let m_exact = digit_masks_from_big_interval(&m_val, &m_val, dm_val);
        let n_exact = digit_masks_from_big_interval(&n_val, &n_val, dn_val);
        let valid_sp = is_prime_big(&n_val);

        length_cases.push(LengthCaseInfo {
            dm: dm_val,
            dn: dn_val,
            status: if valid_sp {
                "Solution Found".to_string()
            } else {
                "Eliminated (n composite)".to_string()
            },
            m_lo: m_val.clone(),
            m_hi: m_val.clone(),
            n_lo: n_val.clone(),
            n_hi: n_val.clone(),
            m_masks: m_exact.clone(),
            n_masks: n_exact.clone(),
            branches_checked: 0,
            note: detail_desc.clone(),
        });

        stages.push(StageRecord {
            step: 1,
            title: format!("Direct Digit Divisibility Rule (m = {})", m_u32),
            allowed_lengths: format!("({},{})", dm_val, dn_val),
            m_digit_ranges: format_number_masks(&m_exact, "m"),
            n_digit_ranges: format_number_masks(&n_exact, "n"),
            remaining_space: 1.0,
            reduction_pct: calc_reduction(initial_space, 1.0),
            explanation: format!(
                "{}. {}. Exact quotient n = {} determined immediately.",
                rule_desc,
                detail_desc,
                format_big_compact(&n_val, 30)
            ),
        });

        let trace = build_hensel_trace_big(&x, &m_val, &n_val);
        let status_message = if valid_sp {
            format!(
                "Valid semiprime factored: {} = {} × {}",
                format_big_compact(&x, 28),
                m_u32,
                format_big_compact(&n_val, 28)
            )
        } else {
            format!(
                "Not a semiprime: {} = {} × {}, where {} is composite.",
                format_big_compact(&x, 28),
                m_u32,
                format_big_compact(&n_val, 28),
                format_big_compact(&n_val, 24)
            )
        };

        return FactorizationReport {
            x,
            k,
            cancelled: false,
            is_valid_semiprime: valid_sp,
            status_message,
            m: Some(m_val),
            n: Some(n_val),
            dm: Some(dm_val),
            dn: Some(dn_val),
            arithmetic_layer: layer_label.to_string(),
            method_used: format!("Direct Digit Rule (single-digit prime m = {})", m_u32),
            threads_used: threads,
            elapsed_ms: t_start.elapsed().as_secs_f64() * 1000.0,
            total_branches: 0,
            initial_space,
            stages,
            length_cases,
            lifting_trace: trace,
        };
    }

    // Passed Stage 1 => gcd(x, 210) = 1 => d_m >= 2 and units in {1, 3, 7, 9}.
    let len_pairs_ge2: Vec<(usize, usize)> = raw_len_pairs
        .iter()
        .copied()
        .filter(|&(dm, _)| dm >= 2)
        .collect();

    let mut space_after_s1: f64 = 0.0;
    for &(dm, dn) in &len_pairs_ge2 {
        let cnt_m = 9.0 * 10f64.powi((dm - 2) as i32) * 4.0;
        let cnt_n = 9.0 * 10f64.powi((dn - 2) as i32) * 4.0;
        space_after_s1 += cnt_m * cnt_n;
    }

    let ge2_len_str = if len_pairs_ge2.len() <= 8 {
        len_pairs_ge2
            .iter()
            .map(|(dm, dn)| format!("({},{})", dm, dn))
            .collect::<Vec<_>>()
            .join(", ")
    } else {
        format!(
            "{} pairs: ({},{}) .. ({},{})",
            len_pairs_ge2.len(),
            len_pairs_ge2[0].0,
            len_pairs_ge2[0].1,
            len_pairs_ge2.last().unwrap().0,
            len_pairs_ge2.last().unwrap().1
        )
    };

    stages.push(StageRecord {
        step: 1,
        title: "Eliminate Single-Digit Primes {2, 3, 5, 7}".to_string(),
        allowed_lengths: ge2_len_str,
        m_digit_ranges: "MSD ∈ {1..9} | Middle ∈ {0..9} | m0 ∈ {1,3,7,9}".to_string(),
        n_digit_ranges: "MSD ∈ {1..9} | Middle ∈ {0..9} | n0 ∈ {1,3,7,9}".to_string(),
        remaining_space: space_after_s1,
        reduction_pct: calc_reduction(initial_space, space_after_s1),
        explanation: "None of the digit rules for 2, 3, 5, or 7 hold; hence gcd(x, 210) = 1, all d_m = 1 cases are removed, and m, n >= 11 with units digits locked to {1, 3, 7, 9}.".to_string(),
    });

    // -------------------------------------------------------------------------
    // Stage 2A: Perfect-Square Check (m = n = sqrt(x))
    // -------------------------------------------------------------------------
    let x_mod4 = (&x % &BigUint::from(4u32)).to_u32().unwrap_or(0);
    let sq_digit_ok = (x0 == 1 || x0 == 9)
        && (sx % 3 == 1)
        && (x_mod4 == 1)
        && matches!(sx % 9, 1 | 4 | 7);
    if sq_digit_ok && (&r * &r == x) {
        let d_r = r.to_str_radix(10).len();
        let r_exact = digit_masks_from_big_interval(&r, &r, d_r);
        let valid_sp = is_prime_big(&r);

        length_cases.push(LengthCaseInfo {
            dm: d_r,
            dn: d_r,
            status: if valid_sp {
                "Solution Found".to_string()
            } else {
                "Eliminated (root composite)".to_string()
            },
            m_lo: r.clone(),
            m_hi: r.clone(),
            n_lo: r.clone(),
            n_hi: r.clone(),
            m_masks: r_exact.clone(),
            n_masks: r_exact.clone(),
            branches_checked: 1,
            note: "Prime square (m = n = sqrt(x))".to_string(),
        });

        stages.push(StageRecord {
            step: 2,
            title: "Perfect Square Check (m = n)".to_string(),
            allowed_lengths: format!("({},{})", d_r, d_r),
            m_digit_ranges: format_number_masks(&r_exact, "m"),
            n_digit_ranges: format_number_masks(&r_exact, "n"),
            remaining_space: 1.0,
            reduction_pct: calc_reduction(initial_space, 1.0),
            explanation: format!(
                "Square preconditions met (x0 ∈ {{1,9}}, S(x) ≡ 1 mod 3, x ≡ 1 mod 4) and {}² = x.",
                format_big_compact(&r, 30)
            ),
        });

        let trace = build_hensel_trace_big(&x, &r, &r);
        let status_message = if valid_sp {
            format!(
                "Valid semiprime (prime square): {} = {}²",
                format_big_compact(&x, 28),
                format_big_compact(&r, 28)
            )
        } else {
            format!(
                "Not a semiprime: {} = {}², where {} is composite.",
                format_big_compact(&x, 28),
                format_big_compact(&r, 28),
                format_big_compact(&r, 24)
            )
        };

        return FactorizationReport {
            x,
            k,
            cancelled: false,
            is_valid_semiprime: valid_sp,
            status_message,
            m: Some(r.clone()),
            n: Some(r),
            dm: Some(d_r),
            dn: Some(d_r),
            arithmetic_layer: layer_label.to_string(),
            method_used: "Digit-Preconditioned Perfect Square Test".to_string(),
            threads_used: threads,
            elapsed_ms: t_start.elapsed().as_secs_f64() * 1000.0,
            total_branches: 1,
            initial_space,
            stages,
            length_cases,
            lifting_trace: trace,
        };
    }

    // -------------------------------------------------------------------------
    // Stage 2B: Valid Digit-Length Cases (d_m, d_n) & Mutual Interval Tightening
    // -------------------------------------------------------------------------
    emit("Stage 2: Interval Bounds", "Computing tight (d_m, d_n) intervals and digit masks...".to_string());

    let eleven = BigUint::from(11u32);
    let max_n_global = &x / &eleven;
    let r_plus_1 = &r + BigUint::one();
    let max_dm = r.to_str_radix(10).len();
    let mut surviving_indices: Vec<usize> = Vec::new();

    for &(dm, dn) in &len_pairs_ge2 {
        if dm > max_dm {
            length_cases.push(LengthCaseInfo {
                dm,
                dn,
                status: "Eliminated".to_string(),
                m_lo: BigUint::zero(),
                m_hi: BigUint::zero(),
                n_lo: BigUint::zero(),
                n_hi: BigUint::zero(),
                m_masks: Vec::new(),
                n_masks: Vec::new(),
                branches_checked: 0,
                note: format!("m <= sqrt(x) restricts d_m <= {}.", max_dm),
            });
            continue;
        }

        let (p_min_m, p_max_m) = digit_prime_bounds_big(dm);
        let (p_min_n, p_max_n) = digit_prime_bounds_big(dn);

        let mut m_lo = eleven.clone().max(p_min_m);
        let mut m_hi = p_max_m.min(r.clone());
        let mut n_lo = r_plus_1.clone().max(p_min_n);
        let mut n_hi = p_max_n.min(max_n_global.clone());

        let mut valid_case = true;
        for _ in 0..3 {
            if m_lo > m_hi || n_lo > n_hi {
                valid_case = false;
                break;
            }
            m_lo = m_lo.max(x.div_ceil(&n_hi));
            m_hi = m_hi.min(&x / &n_lo);
            if m_lo > m_hi {
                valid_case = false;
                break;
            }
            if dm <= 9 {
                if let (Some(lo_u), Some(hi_u)) = (m_lo.to_u128(), m_hi.to_u128()) {
                    if let Some(p_lo) = next_prime_ge_u128(lo_u) {
                        m_lo = BigUint::from(p_lo);
                    }
                    m_hi = BigUint::from(prev_prime_le_u128(hi_u));
                }
            }
            if m_lo > m_hi {
                valid_case = false;
                break;
            }

            n_lo = n_lo.max(x.div_ceil(&m_hi));
            n_hi = n_hi.min(&x / &m_lo);
            if n_lo > n_hi {
                valid_case = false;
                break;
            }
            if dn <= 9 {
                if let (Some(lo_u), Some(hi_u)) = (n_lo.to_u128(), n_hi.to_u128()) {
                    if let Some(p_lo) = next_prime_ge_u128(lo_u) {
                        n_lo = BigUint::from(p_lo);
                    }
                    n_hi = BigUint::from(prev_prime_le_u128(hi_u));
                }
            }
            if n_lo > n_hi {
                valid_case = false;
                break;
            }
        }

        if !valid_case {
            length_cases.push(LengthCaseInfo {
                dm,
                dn,
                status: "Eliminated".to_string(),
                m_lo: BigUint::zero(),
                m_hi: BigUint::zero(),
                n_lo: BigUint::zero(),
                n_hi: BigUint::zero(),
                m_masks: Vec::new(),
                n_masks: Vec::new(),
                branches_checked: 0,
                note: "Product interval does not intersect x.".to_string(),
            });
            continue;
        }

        let mut m_masks = digit_masks_from_big_interval(&m_lo, &m_hi, dm);
        let mut n_masks = digit_masks_from_big_interval(&n_lo, &n_hi, dn);
        m_masks[0] &= COPRIME10_MASK;
        n_masks[0] &= COPRIME10_MASK;

        let idx = length_cases.len();
        let note = format!(
            "m ∈ [{}, {}], n ∈ [{}, {}]",
            format_big_compact(&m_lo, 18),
            format_big_compact(&m_hi, 18),
            format_big_compact(&n_lo, 18),
            format_big_compact(&n_hi, 18)
        );
        length_cases.push(LengthCaseInfo {
            dm,
            dn,
            status: "Allowed".to_string(),
            m_lo,
            m_hi,
            n_lo,
            n_hi,
            m_masks,
            n_masks,
            branches_checked: 0,
            note,
        });
        surviving_indices.push(idx);
    }

    let mut space_after_s2: f64 = 0.0;
    for &idx in &surviving_indices {
        let c = &length_cases[idx];
        let span_m = (&c.m_hi - &c.m_lo).to_f64().unwrap_or(1e30) * 0.4 + 2.0;
        let span_n = (&c.n_hi - &c.n_lo).to_f64().unwrap_or(1e30) * 0.4 + 2.0;
        space_after_s2 += span_m.max(1.0) * span_n.max(1.0);
    }

    let surv_len_str = if surviving_indices.is_empty() {
        "None".to_string()
    } else if surviving_indices.len() <= 8 {
        surviving_indices
            .iter()
            .map(|&i| format!("({},{})", length_cases[i].dm, length_cases[i].dn))
            .collect::<Vec<_>>()
            .join(", ")
    } else {
        let first = &length_cases[surviving_indices[0]];
        let last = &length_cases[*surviving_indices.last().unwrap()];
        format!(
            "{} cases: ({},{}) .. ({},{})",
            surviving_indices.len(),
            first.dm,
            first.dn,
            last.dm,
            last.dn
        )
    };

    stages.push(StageRecord {
        step: 2,
        title: "Determine Valid Digit Lengths & Interval Bounds".to_string(),
        allowed_lengths: surv_len_str.clone(),
        m_digit_ranges: format_aggregated_cases(&length_cases, true),
        n_digit_ranges: format_aggregated_cases(&length_cases, false),
        remaining_space: space_after_s2,
        reduction_pct: calc_reduction(initial_space, space_after_s2),
        explanation: format!(
            "Not a perfect square (sqrt(x) has {} digits). Mutual interval tightening retains {} feasible (d_m, d_n) configuration(s) and clamps leading digits.",
            max_dm,
            surviving_indices.len()
        ),
    });

    if surviving_indices.is_empty() {
        return FactorizationReport {
            x,
            k,
            cancelled: false,
            is_valid_semiprime: false,
            status_message: "No feasible digit-length configuration exists for this input.".to_string(),
            m: None,
            n: None,
            dm: None,
            dn: None,
            arithmetic_layer: layer_label.to_string(),
            method_used: "Interval Elimination".to_string(),
            threads_used: threads,
            elapsed_ms: t_start.elapsed().as_secs_f64() * 1000.0,
            total_branches: 0,
            initial_space,
            stages,
            length_cases,
            lifting_trace: Vec::new(),
        };
    }

    // -------------------------------------------------------------------------
    // Stage 3: Units-Digit Pair Lock (m0, n0) from x0
    // -------------------------------------------------------------------------
    let valid_u_pairs = unit_pairs_for(x0);
    let u_pairs_str = valid_u_pairs
        .iter()
        .map(|(a, b)| format!("({},{})", a, b))
        .collect::<Vec<_>>()
        .join(", ");

    for &idx in &surviving_indices {
        let c = &mut length_cases[idx];
        if c.dm == 2 {
            let mut allowed_tens_mask = 0u16;
            for &(m0_u, _) in valid_u_pairs {
                if (c.m_masks[0] & (1u16 << m0_u)) != 0 {
                    for &t in allowed_m1_2digit(m0_u) {
                        allowed_tens_mask |= 1u16 << t;
                    }
                }
            }
            c.m_masks[1] &= allowed_tens_mask;
        } else if c.dm == 3 && c.m_masks[2] == (1u16 << 2) {
            c.m_masks[1] &= !(1u16 << 0);
        }
    }

    let space_after_s3 = (space_after_s2 / 4.0).max(1.0);
    stages.push(StageRecord {
        step: 3,
        title: format!("Lock Units-Digit Pairs (m0, n0) from x0 = {}", x0),
        allowed_lengths: surv_len_str.clone(),
        m_digit_ranges: format_aggregated_cases(&length_cases, true),
        n_digit_ranges: format_aggregated_cases(&length_cases, false),
        remaining_space: space_after_s3,
        reduction_pct: calc_reduction(initial_space, space_after_s3),
        explanation: format!(
            "From m0·n0 ≡ {} (mod 10), only 4 ordered unit pairs survive: {{{}}}. Choosing m0 uniquely fixes n0 (96% reduction over 100 raw pairs).",
            x0, u_pairs_str
        ),
    });

    // -------------------------------------------------------------------------
    // Stage 4: Universal Tens-Digit Parity Law & Unique n1 Lock
    // -------------------------------------------------------------------------
    let parity_txt = if x1 % 2 == 0 {
        "same parity (both even or both odd)"
    } else {
        "opposite parity (one even, one odd)"
    };
    let space_after_s4 = (space_after_s3 / 10.0).max(1.0);
    stages.push(StageRecord {
        step: 4,
        title: format!("Tens-Digit Parity Law & Unique n1 Lock (x1 = {})", x1),
        allowed_lengths: surv_len_str.clone(),
        m_digit_ranges: format_aggregated_cases(&length_cases, true),
        n_digit_ranges: format!("{}  [n1 unique given m1]", format_aggregated_cases(&length_cases, false)),
        remaining_space: space_after_s4,
        reduction_pct: calc_reduction(initial_space, space_after_s4),
        explanation: format!(
            "Because carry c1 = floor(m0·n0/10) is always even and x1 = {}, m1 and n1 must have {}. Congruence n1 ≡ (x1 - c1 - m1·n0)·inv10(m0) (mod 10) uniquely locks n1.",
            x1, parity_txt
        ),
    });

    // -------------------------------------------------------------------------
    // Stage 5: W_30 Digit-Sum Filter (mod 3 & 9) + Mod-7 Sieve
    // -------------------------------------------------------------------------
    let sx_mod3 = sx % 3;
    let sx_mod9 = sx % 9;
    let mod3_rule = if sx_mod3 == 1 {
        "S(m) ≡ S(n) (mod 3) (both 1 or both 2)"
    } else {
        "S(m) ≢ S(n) (mod 3) (one is 1, the other is 2)"
    };

    let mut effective_m_space: f64 = 0.0;
    for &idx in &surviving_indices {
        let c = &length_cases[idx];
        let span_m = (&c.m_hi - &c.m_lo).to_f64().unwrap_or(1e30) + 1.0;
        effective_m_space += (span_m * (48.0 / 210.0) + 1.0).max(1.0);
    }
    let space_after_s5 = space_after_s4.min(effective_m_space.max(1.0));

    stages.push(StageRecord {
        step: 5,
        title: "W_30 Digit-Sum Filter (mod 3 & 9) + Mod-7 Sieve".to_string(),
        allowed_lengths: surv_len_str.clone(),
        m_digit_ranges: format!("{}  [S(m) ≢ 0 mod 3]", format_aggregated_cases(&length_cases, true)),
        n_digit_ranges: format!(
            "{}  [S(m)·S(n) ≡ {} mod 9]",
            format_aggregated_cases(&length_cases, false),
            sx_mod9
        ),
        remaining_space: space_after_s5,
        reduction_pct: calc_reduction(initial_space, space_after_s5),
        explanation: format!(
            "With S(x) = {} (mod 3 = {}, mod 9 = {}): {}. Under Base-10 lifting, each W_210 candidate m determines at most one companion n.",
            sx, sx_mod3, sx_mod9, mod3_rule
        ),
    });

    // -------------------------------------------------------------------------
    // Stage 6: Dual-Layer Parallel Factorization Engine
    // -------------------------------------------------------------------------
    let mut found_m: Option<BigUint> = None;
    let mut found_n: Option<BigUint> = None;
    let mut total_branches: u64 = 0;
    let mut method_used = String::new();

    if let Some(xu) = x_u128 {
        // =====================================================================
        // LAYER 1: NATIVE u128 + 128-BIT MONTGOMERY FAST PATH (1..38 DIGITS)
        // =====================================================================
        let mut ordered_indices = surviving_indices.clone();
        ordered_indices.sort_by(|&a, &b| {
            let ca = &length_cases[a];
            let cb = &length_cases[b];
            ca.dm
                .cmp(&cb.dm)
                .then_with(|| (&ca.m_hi - &ca.m_lo).cmp(&(&cb.m_hi - &cb.m_lo)))
        });

        // 1A. Parallel Base-10 Hensel Lifting (pure digit lifting for dm <= 7 on k <= 14, or dm <= 5 for larger k)
        let hensel_dm_cap = if k <= 14 { 7 } else { 5 };
        let mut need_accel = false;
        method_used = format!("Parallel Base-10 Hensel Lifting ({} threads, u16 bitmasks)", threads);

        for &idx in &ordered_indices {
            if cancel_flag.load(Ordering::Relaxed) {
                break;
            }
            let dm_c = length_cases[idx].dm;
            let dn_c = length_cases[idx].dn;
            if dm_c <= hensel_dm_cap {
                emit(
                    "Stage 6: Hensel Lifting",
                    format!("Searching ({}d, {}d) via Parallel Base-10 Hensel Lifting...", dm_c, dn_c),
                );
                let (mf, nf, br, limited) =
                    parallel_hensel_solve_u128(xu, &length_cases[idx], 500_000, threads, cancel_flag);
                length_cases[idx].branches_checked = br;
                total_branches += br;
                if let (Some(mv), Some(nv)) = (mf, nf) {
                    found_m = Some(BigUint::from(mv));
                    found_n = Some(BigUint::from(nv));
                    length_cases[idx].status = "Solution Found".to_string();
                    break;
                }
                if limited {
                    need_accel = true;
                }
            } else {
                need_accel = true;
            }
        }

        // 1B. Native u128 Fermat Probe (instant for close factors)
        if found_m.is_none() && need_accel && !cancel_flag.load(Ordering::Relaxed) {
            emit("Stage 6: Fermat Probe", "Testing factors near sqrt(x) in native u128...".to_string());
            if let Some((mv, nv)) = fermat_factor_u128(xu, 4_000, cancel_flag) {
                found_m = Some(BigUint::from(mv));
                found_n = Some(BigUint::from(nv));
                method_used = "Digit Constraints + Native u128 Fermat Accelerator".to_string();
            }
        }

        // 1C. Multi-Threaded 128-Bit Montgomery Brent Pollard-Rho (10x-20x faster than shift-add!)
        if found_m.is_none() && need_accel && !cancel_flag.load(Ordering::Relaxed) {
            emit(
                "Stage 6: Montgomery-128 Pollard-Rho",
                format!("Running Parallel 128-bit Montgomery Pollard-Rho across {} threads...", threads),
            );
            // Budget: generous for <= 26 digits (finishes rapidly), capped for >= 27 digits so SIQS kicks in!
            let rho_budget: u64 = if k <= 26 { 6_000_000 } else { 1_200_000 };
            let (fac_opt, iters) = parallel_pollard_rho_mont128(xu, threads, rho_budget, cancel_flag);
            total_branches += iters;
            if let Some(fac) = fac_opt {
                let other = xu / fac;
                let (mv, nv) = if fac <= other { (fac, other) } else { (other, fac) };
                found_m = Some(BigUint::from(mv));
                found_n = Some(BigUint::from(nv));
                method_used = format!(
                    "Digit Constraints + Parallel 128-bit Montgomery Pollard-Rho ({} threads)",
                    threads
                );
            }
        }

        // 1D. Automatic Escalation to Parallel SIQS/MPQS for hard 27..38-digit balanced semiprimes!
        if found_m.is_none() && need_accel && !cancel_flag.load(Ordering::Relaxed) {
            let (fac_opt, polys) = parallel_siqs_big(&x, threads, cancel_flag, &|msg| {
                emit("Stage 6: Parallel SIQS/MPQS", msg);
            });
            total_branches += polys;
            if let Some(fac) = fac_opt {
                let other = &x / &fac;
                let (mv, nv) = if fac <= other { (fac, other) } else { (other, fac) };
                found_m = Some(mv);
                found_n = Some(nv);
                method_used = format!(
                    "Digit Constraints + Parallel SIQS/MPQS Escalation ({} threads)",
                    threads
                );
            }
        }
    } else {
        // =====================================================================
        // LAYER 2: ARBITRARY-PRECISION BigUint PATH (39..95+ DIGITS)
        // =====================================================================
        // 2A. Fast BigUint Fermat Probe (handles 95-digit close-factor semiprimes in milliseconds!)
        if !cancel_flag.load(Ordering::Relaxed) {
            emit(
                "Stage 6: BigUint Fermat Probe",
                format!("Probing factors near sqrt(x) on {}-digit BigUint...", k),
            );
            if let Some((mv, nv)) = fermat_factor_big(&x, 5_000, cancel_flag) {
                found_m = Some(mv);
                found_n = Some(nv);
                method_used = "Digit Constraints + BigUint Fermat Accelerator (close factors)".to_string();
            }
        }

        // 2B. Multi-Threaded BigUint Brent Pollard-Rho (grabs factors up to ~10 digits quickly)
        if found_m.is_none() && !cancel_flag.load(Ordering::Relaxed) {
            let (fac_opt, iters) = parallel_pollard_rho_big(&x, threads, 35_000, cancel_flag, &|msg| {
                emit("Stage 6: Parallel BigUint Pollard-Rho", msg);
            });
            total_branches += iters;
            if let Some(fac) = fac_opt {
                let other = &x / &fac;
                let (mv, nv) = if fac <= other { (fac, other) } else { (other, fac) };
                found_m = Some(mv);
                found_n = Some(nv);
                method_used = format!(
                    "Digit Constraints + Parallel BigUint Pollard-Rho ({} threads)",
                    threads
                );
            }
        }

        // 2C. Multi-Threaded 5-Tier Suyama Montgomery-XZ ECM (targets up to 22-24 digit factors)
        if found_m.is_none() && !cancel_flag.load(Ordering::Relaxed) {
            let ecm_tiers = if deep_ecm {
                5
            } else if k <= 50 {
                2
            } else if k <= 65 {
                3
            } else {
                5
            };
            let (fac_opt, curves) = parallel_ecm_big(&x, threads, ecm_tiers, cancel_flag, &|msg| {
                emit("Stage 6: Parallel Lenstra ECM", msg);
            });
            total_branches += curves;
            if let Some(fac) = fac_opt {
                let other = &x / &fac;
                let (mv, nv) = if fac <= other { (fac, other) } else { (other, fac) };
                found_m = Some(mv);
                found_n = Some(nv);
                method_used = format!(
                    "Digit Constraints + Parallel Suyama ECM ({} threads, {} curves)",
                    threads, curves
                );
            }
        }

        // 2D. Multi-Threaded SIQS/MPQS (factors balanced 39..60-digit semiprimes in pure Rust!)
        if found_m.is_none() && !cancel_flag.load(Ordering::Relaxed) {
            let (fac_opt, polys) = parallel_siqs_big(&x, threads, cancel_flag, &|msg| {
                emit("Stage 6: Parallel SIQS/MPQS", msg);
            });
            total_branches += polys;
            if let Some(fac) = fac_opt {
                let other = &x / &fac;
                let (mv, nv) = if fac <= other { (fac, other) } else { (other, fac) };
                found_m = Some(mv);
                found_n = Some(nv);
                method_used = format!(
                    "Digit Constraints + Parallel SIQS/MPQS ({} threads, {} polynomials)",
                    threads, polys
                );
            }
        }
    }

    // Handle user cancellation cleanly
    if cancel_flag.load(Ordering::Relaxed) && found_m.is_none() {
        return FactorizationReport {
            x,
            k,
            cancelled: true,
            is_valid_semiprime: false,
            status_message: "Factorization cancelled by user.".to_string(),
            m: None,
            n: None,
            dm: None,
            dn: None,
            arithmetic_layer: layer_label.to_string(),
            method_used: "Cancelled".to_string(),
            threads_used: threads,
            elapsed_ms: t_start.elapsed().as_secs_f64() * 1000.0,
            total_branches,
            initial_space,
            stages,
            length_cases,
            lifting_trace: Vec::new(),
        };
    }

    // Finalize report if factors were discovered
    if let (Some(m_val), Some(n_val)) = (found_m, found_n) {
        let dm_f = m_val.to_str_radix(10).len();
        let dn_f = n_val.to_str_radix(10).len();
        for &idx in &surviving_indices {
            if length_cases[idx].dm == dm_f && length_cases[idx].dn == dn_f {
                length_cases[idx].status = "Solution Found".to_string();
            }
        }

        let m_exact = digit_masks_from_big_interval(&m_val, &m_val, dm_f);
        let n_exact = digit_masks_from_big_interval(&n_val, &n_val, dn_f);
        let valid_sp = is_prime_big(&m_val) && is_prime_big(&n_val) && (&m_val * &n_val == x);

        stages.push(StageRecord {
            step: 6,
            title: "Final Factorization & Complete Digit Lock".to_string(),
            allowed_lengths: format!("({},{})", dm_f, dn_f),
            m_digit_ranges: format_number_masks(&m_exact, "m"),
            n_digit_ranges: format_number_masks(&n_exact, "n"),
            remaining_space: 1.0,
            reduction_pct: calc_reduction(initial_space, 1.0),
            explanation: format!(
                "Resolved via {} ({} operations/branches). All decimal digits are uniquely locked: m = {} ({}d) and n = {} ({}d).",
                method_used,
                format_digits_commas(&total_branches.to_string()),
                format_big_compact(&m_val, 26),
                dm_f,
                format_big_compact(&n_val, 26),
                dn_f
            ),
        });

        let trace = build_hensel_trace_big(&x, &m_val, &n_val);
        let status_message = if valid_sp {
            format!(
                "Valid semiprime factored: {} = {} × {}",
                format_big_compact(&x, 24),
                format_big_compact(&m_val, 24),
                format_big_compact(&n_val, 24)
            )
        } else {
            format!(
                "Factored as {} × {}, but input is NOT a semiprime (at least one factor is composite).",
                format_big_compact(&m_val, 24),
                format_big_compact(&n_val, 24)
            )
        };

        return FactorizationReport {
            x,
            k,
            cancelled: false,
            is_valid_semiprime: valid_sp,
            status_message,
            m: Some(m_val),
            n: Some(n_val),
            dm: Some(dm_f),
            dn: Some(dn_f),
            arithmetic_layer: layer_label.to_string(),
            method_used,
            threads_used: threads,
            elapsed_ms: t_start.elapsed().as_secs_f64() * 1000.0,
            total_branches,
            initial_space,
            stages,
            length_cases,
            lifting_trace: trace,
        };
    }

    FactorizationReport {
        x,
        k,
        cancelled: false,
        is_valid_semiprime: false,
        status_message: "Unable to factor this input within current pure-Rust resource limits."
            .to_string(),
        m: None,
        n: None,
        dm: None,
        dn: None,
        arithmetic_layer: layer_label.to_string(),
        method_used,
        threads_used: threads,
        elapsed_ms: t_start.elapsed().as_secs_f64() * 1000.0,
        total_branches,
        initial_space,
        stages,
        length_cases,
        lifting_trace: Vec::new(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_pipeline_5digit_to_24digit_u128_layer() {
        let cancel = Arc::new(AtomicBool::new(false));
        let cases: &[(&str, &str)] = &[
            ("2", "2"),
            ("7", "5003"),
            ("43", "1361"),
            ("127", "127"),
            ("307", "317"),
            ("100003", "999983"),
            ("316227766069", "471828182849"), // 24-digit balanced -> Montgomery Rho
        ];
        for &(ms, ns) in cases {
            let m_exp = BigUint::parse_bytes(ms.as_bytes(), 10).unwrap();
            let n_exp = BigUint::parse_bytes(ns.as_bytes(), 10).unwrap();
            let x = &m_exp * &n_exp;
            let rep = factor_k_digit_semiprime(x, 4, false, &cancel, &|_| {});
            assert!(rep.is_valid_semiprime, "Failed for {} * {}", ms, ns);
            assert_eq!(rep.m, Some(m_exp));
            assert_eq!(rep.n, Some(n_exp));
            assert!(rep.lifting_trace.iter().all(|s| s.mod_check.starts_with("OK")));
        }
    }

    #[test]
    fn test_pipeline_95digit_biguint_layer() {
        let cancel = Arc::new(AtomicBool::new(false));
        // 1. 95-digit unbalanced (10d * 86d) -> BigUint Pollard-Rho / ECM
        let m1 = BigUint::parse_bytes(b"1000123459", 10).unwrap();
        let n1 = BigUint::parse_bytes(
            b"10000000000000000000000000000000000000000000000000000000000000000000000000000000777783",
            10,
        )
        .unwrap();
        let x1 = &m1 * &n1;
        assert_eq!(x1.to_str_radix(10).len(), 95);
        let rep1 = factor_k_digit_semiprime(x1, 4, false, &cancel, &|_| {});
        assert!(rep1.is_valid_semiprime);
        assert_eq!(rep1.m, Some(m1));
        assert_eq!(rep1.n, Some(n1));

        // 2. 95-digit close factors (48d * 48d) -> BigUint Fermat
        let m2 = BigUint::parse_bytes(b"141421356237309504880168872420969807856967187503", 10)
            .unwrap();
        let n2 = BigUint::parse_bytes(b"141421356237309504880168872420969807856967187811", 10)
            .unwrap();
        let x2 = &m2 * &n2;
        assert_eq!(x2.to_str_radix(10).len(), 95);
        let rep2 = factor_k_digit_semiprime(x2, 4, false, &cancel, &|_| {});
        assert!(rep2.is_valid_semiprime);
        assert_eq!(rep2.m, Some(m2));
        assert_eq!(rep2.n, Some(n2));
    }
}
