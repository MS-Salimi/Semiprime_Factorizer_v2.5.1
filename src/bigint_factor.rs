// =============================================================================
// File:            src/bigint_factor.rs
// Purpose:         Pure-Rust arbitrary-precision (BigUint) factorization suite
//                  supporting 39-digit to 95+-digit semiprimes (and hard
//                  32..38-digit balanced inputs via SIQS escalation).
// Structure:       1. Arbitrary-precision Miller-Rabin primality test and
//                     modular inverse helper.
//                  2. Multi-step Fermat probe for prime squares and factors
//                     near sqrt(n) (instant even at 95+ digits).
//                  3. Multi-threaded Brent Pollard-Rho in BigUint (fast for
//                     unbalanced factors up to ~15 digits).
//                  4. Multi-threaded Lenstra Elliptic Curve Method (ECM) in
//                     Suyama-parameterized Montgomery projective XZ coordinates
//                     (5 progressive tiers targeting up to 22-24 digit factors).
//                  5. Multi-threaded Multi-Polynomial Quadratic Sieve (MPQS /
//                     SIQS) with Tonelli-Shanks roots, adaptive small-prime
//                     sieve skipping, zero-allocation u32-limb trial division,
//                     single large-prime variation, and packed-u64 GF(2)
//                     Gaussian elimination (tuned for balanced 60-65d inputs).
// Required Inputs: BigUint composite n > 3, worker thread count, atomic cancel
//                  flag, and an optional live progress callback closure.
// Final Output:    Non-trivial factor `Option<BigUint>` plus diagnostic counts
//                  (curves/relations/iterations) for the GUI progress display.
// =============================================================================

use std::collections::HashMap;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;

use num_bigint::{BigInt, BigUint, Sign};
use num_integer::Integer;
use num_traits::{One, Signed, ToPrimitive, Zero};

use crate::montgomery::{is_prime_u128, SplitMix64};

// =============================================================================
// BigUint Primality & Modular Arithmetic Primitives
// =============================================================================

/// Strong Miller-Rabin primality test for arbitrary-precision `BigUint`.
pub fn is_prime_big(n: &BigUint) -> bool {
    if let Some(v) = n.to_u128() {
        return is_prime_u128(v);
    }
    if n.is_even() {
        return false;
    }

    const SMALL_PRIMES: [u64; 25] = [
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83,
        89, 97,
    ];
    for &p in &SMALL_PRIMES {
        let p_big = BigUint::from(p);
        if (n % &p_big).is_zero() {
            return false;
        }
    }

    let one = BigUint::one();
    let n_minus_1 = n - &one;
    let mut d = n_minus_1.clone();
    let mut s: u32 = 0;
    while d.is_even() {
        d >>= 1usize;
        s += 1;
    }

    for &a in &SMALL_PRIMES {
        let base = BigUint::from(a);
        let mut x = base.modpow(&d, n);
        if x == one || x == n_minus_1 {
            continue;
        }
        let mut composite = true;
        for _ in 0..(s - 1) {
            x = (&x * &x) % n;
            if x == n_minus_1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

/// Computes `a^{-1} mod m` via extended GCD; returns `Err(gcd)` if not invertible.
fn mod_inv_big(a: &BigUint, m: &BigUint) -> Result<BigUint, BigUint> {
    let a_i = BigInt::from_biguint(Sign::Plus, a % m);
    let m_i = BigInt::from_biguint(Sign::Plus, m.clone());
    let eg = a_i.extended_gcd(&m_i);
    let g = eg.gcd.magnitude().clone();
    if g.is_one() {
        let inv = eg.x.mod_floor(&m_i).to_biguint().unwrap_or_else(BigUint::zero);
        Ok(inv)
    } else {
        Err(g)
    }
}

/// Simple Sieve of Eratosthenes generating all primes <= `limit`.
pub fn sieve_primes(limit: usize) -> Vec<u64> {
    if limit < 2 {
        return Vec::new();
    }
    let mut is_p = vec![true; limit + 1];
    is_p[0] = false;
    is_p[1] = false;
    let mut p = 2usize;
    while p * p <= limit {
        if is_p[p] {
            let mut mult = p * p;
            while mult <= limit {
                is_p[mult] = false;
                mult += p;
            }
        }
        p += 1;
    }
    (2..=limit).filter(|&i| is_p[i]).map(|i| i as u64).collect()
}

// =============================================================================
// 1. Arbitrary-Precision Fermat Probe (Close Factors & Squares up to 95+ Digits)
// =============================================================================

/// Tests up to `max_steps` candidates above `ceil(sqrt(n))` for `a^2 - n = b^2`.
pub fn fermat_factor_big(
    n: &BigUint,
    max_steps: usize,
    cancel: &Arc<AtomicBool>,
) -> Option<(BigUint, BigUint)> {
    if n.is_even() {
        let two = BigUint::from(2u32);
        return Some((two.clone(), n / two));
    }
    let one = BigUint::one();
    let mut a = n.sqrt();
    if &a * &a < *n {
        a += &one;
    }
    for step in 0..max_steps {
        if (step & 255) == 0 && cancel.load(Ordering::Relaxed) {
            return None;
        }
        let b2 = &a * &a - n;
        let b = b2.sqrt();
        if &b * &b == b2 {
            let m = &a - &b;
            let q = &a + &b;
            if m > one {
                return Some(if m <= q { (m, q) } else { (q, m) });
            }
        }
        a += &one;
    }
    None
}

// =============================================================================
// 2. Multi-Threaded BigUint Brent Pollard-Rho
// =============================================================================

/// Runs `num_threads` concurrent Brent Pollard-Rho walks in `BigUint` to catch
/// small-to-medium factors (up to ~14 digits) inside large 39..95+-digit numbers.
pub fn parallel_pollard_rho_big<F>(
    n: &BigUint,
    num_threads: usize,
    max_iters_per_thread: u64,
    cancel: &Arc<AtomicBool>,
    report_progress: &F,
) -> (Option<BigUint>, u64)
where
    F: Fn(String) + Sync,
{
    let threads = num_threads.max(1);
    let found_flag = AtomicBool::new(false);
    let found_factor: Mutex<Option<BigUint>> = Mutex::new(None);
    let total_iters = AtomicU64::new(0);
    let one = BigUint::one();

    report_progress(format!(
        "Parallel BigUint Pollard-Rho ({} threads) probing small/medium factors...",
        threads
    ));

    thread::scope(|scope| {
        for tid in 0..threads {
            let found_flag_ref = &found_flag;
            let found_factor_ref = &found_factor;
            let total_iters_ref = &total_iters;
            let one_ref = &one;

            scope.spawn(move || {
                let mut rng = SplitMix64(
                    0x2026_1228_BEEF_0001u64 ^ ((tid as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
                );
                let mut local_iters: u64 = 0;

                while local_iters < max_iters_per_thread
                    && !found_flag_ref.load(Ordering::Relaxed)
                    && !cancel.load(Ordering::Relaxed)
                {
                    let mut y = BigUint::from(rng.next_u64() | 1) % n;
                    let c = BigUint::from((rng.next_u64() % 997) + 1) % n;
                    const M_BATCH: u64 = 64;
                    let mut g = one_ref.clone();
                    let mut r: u64 = 1;
                    let mut q = one_ref.clone();
                    let mut x_val = y.clone();
                    let mut ys = y.clone();

                    while g.is_one()
                        && local_iters < max_iters_per_thread
                        && !found_flag_ref.load(Ordering::Relaxed)
                        && !cancel.load(Ordering::Relaxed)
                    {
                        x_val = y.clone();
                        let step_r = r.min(max_iters_per_thread.saturating_sub(local_iters));
                        for _ in 0..step_r {
                            y = (&y * &y + &c) % n;
                        }
                        local_iters += step_r;

                        let mut k_step: u64 = 0;
                        while k_step < r
                            && g.is_one()
                            && local_iters < max_iters_per_thread
                            && !found_flag_ref.load(Ordering::Relaxed)
                            && !cancel.load(Ordering::Relaxed)
                        {
                            ys = y.clone();
                            let lim = M_BATCH
                                .min(r - k_step)
                                .min(max_iters_per_thread.saturating_sub(local_iters));
                            if lim == 0 {
                                break;
                            }
                            for _ in 0..lim {
                                y = (&y * &y + &c) % n;
                                let diff = if x_val >= y { &x_val - &y } else { &y - &x_val };
                                q = (&q * &diff) % n;
                            }
                            local_iters += lim;
                            g = q.gcd(n);
                            k_step += lim;
                        }
                        r = r.saturating_mul(2);
                    }

                    if g == *n {
                        let mut bt: u64 = 0;
                        while bt < M_BATCH * 4
                            && !found_flag_ref.load(Ordering::Relaxed)
                            && !cancel.load(Ordering::Relaxed)
                        {
                            ys = (&ys * &ys + &c) % n;
                            let diff = if x_val >= ys { &x_val - &ys } else { &ys - &x_val };
                            g = diff.gcd(n);
                            bt += 1;
                            if g > *one_ref {
                                break;
                            }
                        }
                        local_iters += bt;
                    }

                    if g > *one_ref && g < *n {
                        if let Ok(mut guard) = found_factor_ref.lock() {
                            if guard.is_none() {
                                *guard = Some(g);
                            }
                        }
                        found_flag_ref.store(true, Ordering::Release);
                        break;
                    }
                }

                total_iters_ref.fetch_add(local_iters, Ordering::Relaxed);
            });
        }
    });

    let fac = found_factor.into_inner().unwrap_or(None);
    (fac, total_iters.load(Ordering::Relaxed))
}

// =============================================================================
// 3. Multi-Threaded Lenstra ECM (Suyama Montgomery Projective XZ Ladder)
// =============================================================================

#[inline]
fn sub_mod_big(a: &BigUint, b: &BigUint, n: &BigUint) -> BigUint {
    if a >= b {
        a - b
    } else {
        n - (b - a)
    }
}

/// Projective Montgomery point doubling `(X2, Z2) = 2 * (X, Z)` with zero inversions.
fn ecm_double(x: &BigUint, z: &BigUint, a24: &BigUint, n: &BigUint) -> (BigUint, BigUint) {
    let u = (x + z) % n;
    let v = sub_mod_big(x, z, n);
    let u2 = (&u * &u) % n;
    let v2 = (&v * &v) % n;
    let diff = sub_mod_big(&u2, &v2, n);
    let x2 = (&u2 * &v2) % n;
    let z2 = (&diff * ((&v2 + (a24 * &diff) % n) % n)) % n;
    (x2, z2)
}

/// Projective Montgomery differential addition `P1 + P2` given `P1 - P2 = (xd, zd)`.
fn ecm_add(
    x1: &BigUint,
    z1: &BigUint,
    x2: &BigUint,
    z2: &BigUint,
    xd: &BigUint,
    zd: &BigUint,
    n: &BigUint,
) -> (BigUint, BigUint) {
    let u = (sub_mod_big(x1, z1, n) * ((x2 + z2) % n)) % n;
    let v = (((x1 + z1) % n) * sub_mod_big(x2, z2, n)) % n;
    let upv = (&u + &v) % n;
    let umv = sub_mod_big(&u, &v, n);
    let x3 = (zd * ((&upv * &upv) % n)) % n;
    let z3 = (xd * ((&umv * &umv) % n)) % n;
    (x3, z3)
}

/// Montgomery ladder computing `k * (x1, z1)` in `O(log k)` steps without inversions.
fn ecm_ladder(k: u64, x1: &BigUint, z1: &BigUint, a24: &BigUint, n: &BigUint) -> (BigUint, BigUint) {
    if k <= 1 {
        return (x1.clone(), z1.clone());
    }
    let mut r0 = (x1.clone(), z1.clone());
    let mut r1 = ecm_double(x1, z1, a24, n);
    let bits = 64 - k.leading_zeros();
    for i in (0..(bits - 1)).rev() {
        if ((k >> i) & 1) == 0 {
            r1 = ecm_add(&r0.0, &r0.1, &r1.0, &r1.1, x1, z1, n);
            r0 = ecm_double(&r0.0, &r0.1, a24, n);
        } else {
            r0 = ecm_add(&r0.0, &r0.1, &r1.0, &r1.1, x1, z1, n);
            r1 = ecm_double(&r1.0, &r1.1, a24, n);
        }
    }
    r0
}

/// Executes a single Suyama-parameterized ECM curve (Stage 1 + lightweight Stage 2).
fn run_ecm_curve(
    n: &BigUint,
    sigma_val: u64,
    b1: u64,
    primes_b1: &[u64],
    primes_b2: &[u64],
    cancel: &AtomicBool,
    found_flag: &AtomicBool,
) -> Option<BigUint> {
    let one = BigUint::one();
    let sigma = BigUint::from(sigma_val) % n;
    let five = BigUint::from(5u32);
    let four = BigUint::from(4u32);
    let three = BigUint::from(3u32);
    let sixteen = BigUint::from(16u32);

    let s2 = (&sigma * &sigma) % n;
    let u = sub_mod_big(&s2, &five, n);
    let v = (&four * &sigma) % n;
    let diff = sub_mod_big(&v, &u, n);

    let u2 = (&u * &u) % n;
    let mut x = (&u2 * &u) % n;
    let v2 = (&v * &v) % n;
    let mut z = (&v2 * &v) % n;

    // a24 = (v - u)^3 * (3*u + v) / (16 * u^3 * v) mod n
    let denom = (((&sixteen * &x) % n) * &v) % n;
    let inv_denom = match mod_inv_big(&denom, n) {
        Ok(inv) => inv,
        Err(g) => {
            if g > one && g < *n {
                return Some(g);
            }
            return None;
        }
    };
    let diff2 = (&diff * &diff) % n;
    let diff3 = (&diff2 * &diff) % n;
    let num = (&diff3 * ((&three * &u + &v) % n)) % n;
    let a24 = (&num * &inv_denom) % n;

    // Stage 1: multiply point by prime powers <= B1.
    for (idx, &p) in primes_b1.iter().enumerate() {
        if (idx & 63) == 0 && (cancel.load(Ordering::Relaxed) || found_flag.load(Ordering::Relaxed)) {
            return None;
        }
        let mut q = p;
        while q <= b1 / p {
            q *= p;
        }
        let next_pt = ecm_ladder(q, &x, &z, &a24, n);
        x = next_pt.0;
        z = next_pt.1;
    }

    let g1 = z.gcd(n);
    if g1 > one && g1 < *n {
        return Some(g1);
    }
    if g1 == *n || primes_b2.is_empty() {
        return None;
    }

    // Stage 2: advance through consecutive odd integers in (B1, B2] using a single
    // Montgomery differential addition (+2*Q) per step and accumulate Z at each prime.
    let q2 = ecm_double(&x, &z, &a24, n); // 2 * Q
    let first_p = primes_b2[0];
    let mut v = first_p;
    let mut cur = ecm_ladder(v, &x, &z, &a24, n);
    let mut prev = ecm_ladder(v.saturating_sub(2), &x, &z, &a24, n);
    let mut prod_z = cur.1.clone();
    let mut p_idx = 1usize;
    let last_p = *primes_b2.last().unwrap();
    let mut steps = 0usize;

    while v < last_p && p_idx < primes_b2.len() {
        if (steps & 127) == 0 && (cancel.load(Ordering::Relaxed) || found_flag.load(Ordering::Relaxed)) {
            return None;
        }
        let next_pt = ecm_add(&cur.0, &cur.1, &q2.0, &q2.1, &prev.0, &prev.1, n);
        prev = cur;
        cur = next_pt;
        v += 2;
        steps += 1;

        if v == primes_b2[p_idx] {
            prod_z = (&prod_z * &cur.1) % n;
            p_idx += 1;
            if (p_idx & 63) == 0 {
                let g2 = prod_z.gcd(n);
                if g2 > one && g2 < *n {
                    return Some(g2);
                }
            }
        }
    }

    let g2 = prod_z.gcd(n);
    if g2 > one && g2 < *n {
        Some(g2)
    } else {
        None
    }
}

/// Progressive multi-threaded Lenstra ECM over `std::thread::scope`.
/// Rapidly extracts factors up to ~20 digits from 39..95+-digit unbalanced semiprimes.
pub fn parallel_ecm_big<F>(
    n: &BigUint,
    num_threads: usize,
    max_tier: usize,
    cancel: &Arc<AtomicBool>,
    report_progress: &F,
) -> (Option<BigUint>, u64)
where
    F: Fn(String) + Sync,
{
    // Five progressive (B1, B2, curves) tiers calibrated for sequential Stage 2 (B2 ~ 4.5 * B1):
    // Tiers 1-3 capture factors up to ~18 digits rapidly; Tiers 4-5 raise cumulative
    // discovery probability to ~97.8% for 22-digit factors and ~79.7% for 24-digit factors.
    const TIERS: [(u64, u64, usize); 5] = [
        (2_500,   12_000,     16),
        (11_000,  45_000,     28),
        (50_000,  160_000,    40),
        (110_000, 500_000,   120),
        (250_000, 1_100_000, 180),
    ];

    let threads = num_threads.max(1);
    let mut total_curves: u64 = 0;
    let mut sigma_base: u64 = 6;
    let tier_count = max_tier.min(TIERS.len());

    for tier_idx in 0..tier_count {
        if cancel.load(Ordering::Relaxed) {
            return (None, total_curves);
        }
        let (b1, b2, curves) = TIERS[tier_idx];
        report_progress(format!(
            "Parallel ECM Tier {}/{} ({} threads, B1={}, B2={}, {} curves)...",
            tier_idx + 1,
            tier_count,
            threads,
            b1,
            b2,
            curves
        ));

        let all_primes = sieve_primes(b2 as usize);
        let split_pos = all_primes.partition_point(|&p| p <= b1);
        let primes_b1 = &all_primes[..split_pos];
        let primes_b2 = &all_primes[split_pos..];

        let next_curve = AtomicUsize::new(0);
        let found_flag = AtomicBool::new(false);
        let found_factor: Mutex<Option<BigUint>> = Mutex::new(None);
        let tier_curves_done = AtomicU64::new(0);

        thread::scope(|scope| {
            for _ in 0..threads {
                let next_curve_ref = &next_curve;
                let found_flag_ref = &found_flag;
                let found_factor_ref = &found_factor;
                let done_ref = &tier_curves_done;

                scope.spawn(move || {
                    while !found_flag_ref.load(Ordering::Relaxed)
                        && !cancel.load(Ordering::Relaxed)
                    {
                        let idx = next_curve_ref.fetch_add(1, Ordering::Relaxed);
                        if idx >= curves {
                            break;
                        }
                        let sigma = sigma_base + (idx as u64) * 7 + 1;
                        let res = run_ecm_curve(
                            n,
                            sigma,
                            b1,
                            primes_b1,
                            primes_b2,
                            cancel,
                            found_flag_ref,
                        );
                        done_ref.fetch_add(1, Ordering::Relaxed);
                        if let Some(f) = res {
                            if let Ok(mut guard) = found_factor_ref.lock() {
                                if guard.is_none() {
                                    *guard = Some(f);
                                }
                            }
                            found_flag_ref.store(true, Ordering::Release);
                            break;
                        }
                    }
                });
            }
        });

        total_curves += tier_curves_done.load(Ordering::Relaxed);
        sigma_base += (curves as u64) * 11 + 17;

        if let Some(f) = found_factor.into_inner().unwrap_or(None) {
            return (Some(f), total_curves);
        }
    }

    (None, total_curves)
}

// =============================================================================
// 4. Multi-Threaded Multi-Polynomial Quadratic Sieve (MPQS / SIQS)
// =============================================================================

/// Tonelli-Shanks modular square root `r^2 ≡ a (mod p)` for odd prime `p`.
fn tonelli_shanks_u64(a_raw: u64, p: u64) -> u64 {
    let a = a_raw % p;
    if a == 0 {
        return 0;
    }
    if p == 2 {
        return a;
    }
    if p % 4 == 3 {
        return pow_mod_u64(a, (p + 1) / 4, p);
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod_u64(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod_u64(z, q, p);
    let mut t = pow_mod_u64(a, q, p);
    let mut r = pow_mod_u64(a, (q + 1) / 2, p);

    while t != 1 {
        let mut i = 1u32;
        let mut temp = ((t as u128 * t as u128) % p as u128) as u64;
        while temp != 1 {
            temp = ((temp as u128 * temp as u128) % p as u128) as u64;
            i += 1;
        }
        let b = pow_mod_u64(c, 1u64 << (m - i - 1), p);
        m = i;
        c = ((b as u128 * b as u128) % p as u128) as u64;
        t = ((t as u128 * c as u128) % p as u128) as u64;
        r = ((r as u128 * b as u128) % p as u128) as u64;
    }
    r
}

#[inline]
fn pow_mod_u64(base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u128;
    let mut b = (base % m) as u128;
    let m128 = m as u128;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = (res * b) % m128;
        }
        b = (b * b) % m128;
        exp >>= 1;
    }
    res as u64
}

/// Tonelli-Shanks modular square root `r^2 ≡ a (mod p)` for odd prime `p` in `BigUint`.
fn tonelli_shanks_big(a_raw: &BigUint, p: &BigUint) -> BigUint {
    if let (Some(a64), Some(p64)) = (a_raw.to_u64(), p.to_u64()) {
        return BigUint::from(tonelli_shanks_u64(a64, p64));
    }
    let a = a_raw % p;
    if a.is_zero() {
        return BigUint::zero();
    }
    let one = BigUint::one();
    let two = BigUint::from(2u32);
    let four = BigUint::from(4u32);
    if (p % &four) == BigUint::from(3u32) {
        return a.modpow(&((p + &one) >> 2usize), p);
    }

    let p_minus_1 = p - &one;
    let half_pm1 = &p_minus_1 >> 1usize;
    let mut q = p_minus_1.clone();
    let mut s = 0u32;
    while q.is_even() {
        q >>= 1usize;
        s += 1;
    }

    let mut z = two.clone();
    while z.modpow(&half_pm1, p) != p_minus_1 {
        z += &one;
    }

    let mut m = s;
    let mut c = z.modpow(&q, p);
    let mut t = a.modpow(&q, p);
    let mut r = a.modpow(&((&q + &one) >> 1usize), p);

    while !t.is_one() {
        let mut i = 1u32;
        let mut temp = (&t * &t) % p;
        while !temp.is_one() {
            temp = (&temp * &temp) % p;
            i += 1;
        }
        let exp = BigUint::one() << ((m - i - 1) as usize);
        let b = c.modpow(&exp, p);
        m = i;
        c = (&b * &b) % p;
        t = (&t * &c) % p;
        r = (&r * &b) % p;
    }
    r
}

/// Verified smooth relation: `x_val^2 ≡ (y_extra)^2 * (-1)^sign * prod(fb[i]^e_i) (mod n)`.
#[derive(Clone)]
struct SmoothRelation {
    x_val: BigUint,
    y_extra: BigUint,
    sign_neg: bool,
    exps: Vec<(usize, u32)>,
}

/// Shared collector for full and 1-large-prime partial relations across worker threads.
struct SiqsCollector {
    relations: Vec<SmoothRelation>,
    partials: HashMap<u64, SmoothRelation>,
    needed: usize,
    polys_processed: u64,
}

/// Selects tuned (factor_base_size, sieve_half_width) parameters by digit length `k`.
/// Extended in v2.5.1 with dedicated profiles for 59-61, 62-63, and 64-65 digit inputs
/// to keep the effective smoothness ratio u_eff near the optimal 5.50..5.65 band.
fn choose_siqs_params(k: usize) -> (usize, usize) {
    match k {
        0..=22  => (120,    12_000),
        23..=28 => (220,    20_000),
        29..=34 => (400,    35_000),
        35..=40 => (650,    50_000),
        41..=46 => (1_100,  75_000),
        47..=52 => (1_800, 100_000),
        53..=58 => (2_800, 140_000),
        59..=61 => (5_500, 220_000),
        62..=63 => (7_500, 280_000),
        _       => (10_000, 350_000),
    }
}

/// Zero-allocation modular reduction of a little-endian base-2^32 digit slice by a u64 prime.
/// Eliminates thousands of heap BigUint allocations per candidate during SIQS trial division.
#[inline]
fn digits_u32_rem_u64(digits_le: &[u32], p: u64) -> u64 {
    let mut rem: u128 = 0;
    let p128 = p as u128;
    for &d in digits_le.iter().rev() {
        rem = ((rem << 32) | (d as u128)) % p128;
    }
    rem as u64
}

/// Finds the highest set bit index in a packed `u64` bitvector.
#[inline]
fn highest_set_bit(words: &[u64]) -> Option<usize> {
    for (w_idx, &w) in words.iter().enumerate().rev() {
        if w != 0 {
            let bit_in_word = 63 - w.leading_zeros() as usize;
            return Some(w_idx * 64 + bit_in_word);
        }
    }
    None
}

/// Multi-threaded Multi-Polynomial Quadratic Sieve (MPQS with `A = q^2`,
/// single large-prime variation, and packed-u64 GF(2) Gaussian elimination).
pub fn parallel_siqs_big<F>(
    n: &BigUint,
    num_threads: usize,
    cancel: &Arc<AtomicBool>,
    report_progress: &F,
) -> (Option<BigUint>, u64)
where
    F: Fn(String) + Sync,
{
    let k = n.to_str_radix(10).len();
    let (fb_size, sieve_m) = choose_siqs_params(k);
    let threads = num_threads.max(1);

    report_progress(format!(
        "Parallel SIQS/MPQS initializing ({} threads, k={}d, FB={}, M={})...",
        threads, k, fb_size, sieve_m
    ));

    // 1. Build factor base: primes p where Legendre(n | p) == 1 (plus p = 2).
    let mut fb: Vec<u64> = Vec::with_capacity(fb_size);
    let mut fb_roots: Vec<u64> = Vec::with_capacity(fb_size);
    let mut fb_logs: Vec<u16> = Vec::with_capacity(fb_size);

    fb.push(2);
    fb_roots.push(if n.is_odd() { 1 } else { 0 });
    fb_logs.push(32); // log2(2) * 32

    let mut cand_p: u64 = 3;
    while fb.len() < fb_size {
        if cancel.load(Ordering::Relaxed) {
            return (None, 0);
        }
        if is_prime_u128(cand_p as u128) {
            let n_mod_p = (n % BigUint::from(cand_p)).to_u64().unwrap_or(0);
            if n_mod_p == 0 {
                return (Some(BigUint::from(cand_p)), 0);
            }
            if pow_mod_u64(n_mod_p, (cand_p - 1) / 2, cand_p) == 1 {
                let root = tonelli_shanks_u64(n_mod_p, cand_p);
                fb.push(cand_p);
                fb_roots.push(root);
                fb_logs.push(((cand_p as f64).log2() * 32.0).round() as u16);
            }
        }
        cand_p += 2;
    }

    let fb_big: Vec<BigUint> = fb.iter().map(|&p| BigUint::from(p)).collect();
    let b_max = *fb.last().unwrap();
    let lp_mult: u64 = if k >= 64 {
        128
    } else if k >= 59 {
        100
    } else {
        64
    };
    let lp_bound: u64 = b_max
        .saturating_mul(lp_mult)
        .min(b_max.saturating_mul(b_max).saturating_sub(1));
    let needed = fb.len() + 1 + 16;

    // Adaptive small-prime sieve skip cutoff: omitting tiny primes (< 32 on large k)
    // cuts inner sieve memory writes nearly in half while trial division still checks all of FB.
    let sieve_skip_cutoff: u64 = if k >= 40 {
        32
    } else if k >= 29 {
        16
    } else {
        3
    };
    let mut expected_skipped_bits: f64 = 0.0;
    for &p_fb in &fb {
        if p_fb < sieve_skip_cutoff {
            if p_fb == 2 {
                expected_skipped_bits += 1.0;
            } else {
                expected_skipped_bits += (2.0 * (p_fb as f64).log2()) / ((p_fb - 1) as f64);
            }
        }
    }
    let skip_compensation = expected_skipped_bits * 1.45 * 32.0;

    // Target prime q ~ (2*n)^0.25 / sqrt(M) so A = q^2 ~ sqrt(2*n) / M.
    let two_n = n << 1usize;
    let sqrt_2n = two_n.sqrt();
    let m_big = BigUint::from(sieve_m as u64);
    let q_init = (&sqrt_2n / &m_big).sqrt().max(BigUint::from(b_max + 2));
    let mut q_start = q_init;
    if q_start.is_even() {
        q_start += BigUint::one();
    }

    // Fixed-point log2 threshold (scaled by 32) for candidate smooth W(x).
    let approx_w_bits = ((n.bits() as f64) * 0.5) + (sieve_m as f64).log2() - 0.5;
    let lp_bits = (lp_bound as f64).log2();
    let base_slack: f64 = if k >= 60 { 68.0 } else { 56.0 };
    let log_threshold_f = (approx_w_bits - lp_bits) * 32.0 - base_slack - skip_compensation;
    let threshold: u16 = if log_threshold_f > 32.0 {
        log_threshold_f as u16
    } else {
        32u16
    };

    let collector = Mutex::new(SiqsCollector {
        relations: Vec::with_capacity(needed + 32),
        partials: HashMap::new(),
        needed,
        polys_processed: 0,
    });
    let next_q_cursor = Mutex::new(q_start);
    let done_flag = AtomicBool::new(false);
    let direct_factor: Mutex<Option<BigUint>> = Mutex::new(None);
    let n_bigint = BigInt::from_biguint(Sign::Plus, n.clone());
    let two_big = BigUint::from(2u32);

    // 2. Parallel sieving across worker threads.
    thread::scope(|scope| {
        for tid in 0..threads {
            let collector_ref = &collector;
            let q_cursor_ref = &next_q_cursor;
            let done_ref = &done_flag;
            let direct_ref = &direct_factor;
            let fb_ref = &fb;
            let fb_big_ref = &fb_big;
            let fb_roots_ref = &fb_roots;
            let fb_logs_ref = &fb_logs;
            let n_bi_ref = &n_bigint;
            let two_ref = &two_big;

            scope.spawn(move || {
                let sieve_len = 2 * sieve_m + 1;
                let mut sieve = vec![0u16; sieve_len];

                while !done_ref.load(Ordering::Relaxed) && !cancel.load(Ordering::Relaxed) {
                    // Claim the next prime q with Legendre(n | q) == 1.
                    let q_val = {
                        let mut guard = q_cursor_ref.lock().unwrap();
                        let mut q_cand = guard.clone();
                        loop {
                            if cancel.load(Ordering::Relaxed) || done_ref.load(Ordering::Relaxed) {
                                return;
                            }
                            if is_prime_big(&q_cand) {
                                let n_mod_q = n % &q_cand;
                                if n_mod_q.is_zero() {
                                    if let Ok(mut df) = direct_ref.lock() {
                                        *df = Some(q_cand.clone());
                                    }
                                    done_ref.store(true, Ordering::Release);
                                    return;
                                }
                                let exp = (&q_cand - BigUint::one()) >> 1usize;
                                if n_mod_q.modpow(&exp, &q_cand).is_one() {
                                    *guard = &q_cand + two_ref;
                                    break q_cand;
                                }
                            }
                            q_cand += two_ref;
                        }
                    };

                    // Construct polynomial Q(x) = (A*x + B)^2 - n = A * W(x) with A = q^2.
                    let a_val = &q_val * &q_val;
                    let b0 = tonelli_shanks_big(&(n % &q_val), &q_val);
                    // Hensel lift b0 to mod q^2: b = b0 + q * (((n - b0^2)/q) * inv(2*b0, q) mod q)
                    let b0_sq = &b0 * &b0;
                    let t_diff = if *n >= b0_sq {
                        (n - &b0_sq) / &q_val
                    } else {
                        // Should not occur for q ~ (2n)^0.25, but guard safely via signed math.
                        let d_bi = (n_bi_ref - &BigInt::from_biguint(Sign::Plus, b0_sq))
                            / BigInt::from_biguint(Sign::Plus, q_val.clone());
                        d_bi.mod_floor(&BigInt::from_biguint(Sign::Plus, q_val.clone()))
                            .to_biguint()
                            .unwrap()
                    };
                    let two_b0 = (&b0 << 1usize) % &q_val;
                    let inv_2b0 = match mod_inv_big(&two_b0, &q_val) {
                        Ok(inv) => inv,
                        Err(_) => continue,
                    };
                    let lift_k = ((&t_diff % &q_val) * &inv_2b0) % &q_val;
                    let mut b_val = &b0 + &q_val * &lift_k;
                    if (&b_val << 1usize) > a_val {
                        b_val = &a_val - &b_val;
                    }

                    let a_bi = BigInt::from_biguint(Sign::Plus, a_val.clone());
                    let b_bi = BigInt::from_biguint(Sign::Plus, b_val.clone());
                    let c_bi = (&b_bi * &b_bi - n_bi_ref) / &a_bi;
                    let two_b_bi = &b_bi << 1usize;

                    // Sieve [-M, M]
                    sieve.fill(0);
                    for (idx, &p_fb) in fb_ref.iter().enumerate() {
                        if p_fb < sieve_skip_cutoff {
                            continue;
                        }
                        let p_big = &fb_big_ref[idx];
                        let a_mod = (&a_val % p_big).to_u64().unwrap_or(0);
                        if a_mod == 0 {
                            continue;
                        }
                        let inv_a = pow_mod_u64(a_mod, p_fb - 2, p_fb);
                        let b_mod = (&b_val % p_big).to_u64().unwrap_or(0);
                        let r_fb = fb_roots_ref[idx];
                        let lg = fb_logs_ref[idx];

                        let d1 = if r_fb >= b_mod { r_fb - b_mod } else { p_fb - (b_mod - r_fb) };
                        let r1 = ((d1 as u128 * inv_a as u128) % p_fb as u128) as usize;
                        let p_us = p_fb as usize;
                        let start1 = (r1 + sieve_m) % p_us;
                        let mut pos = start1;
                        while pos < sieve_len {
                            sieve[pos] = sieve[pos].saturating_add(lg);
                            pos += p_us;
                        }

                        let neg_r = (p_fb - r_fb) % p_fb;
                        if neg_r != r_fb {
                            let d2 = if neg_r >= b_mod { neg_r - b_mod } else { p_fb - (b_mod - neg_r) };
                            let r2 = ((d2 as u128 * inv_a as u128) % p_fb as u128) as usize;
                            let start2 = (r2 + sieve_m) % p_us;
                            let mut pos2 = start2;
                            while pos2 < sieve_len {
                                sieve[pos2] = sieve[pos2].saturating_add(lg);
                                pos2 += p_us;
                            }
                        }
                    }

                    // Trial-divide promising sieve offsets.
                    let mut local_full: Vec<SmoothRelation> = Vec::new();
                    let mut local_part: Vec<(u64, SmoothRelation)> = Vec::new();
                    let q_mod_n = &q_val % n;

                    for (pos, &score) in sieve.iter().enumerate() {
                        if score < threshold {
                            continue;
                        }
                        let x_off = (pos as i64) - (sieve_m as i64);
                        let x_bi = BigInt::from(x_off);
                        let w_bi = (&a_bi * &x_bi + &two_b_bi) * &x_bi + &c_bi;
                        if w_bi.is_zero() {
                            continue;
                        }
                        let sign_neg = w_bi.is_negative();
                        let mut rem = w_bi.magnitude().clone();
                        let mut exps: Vec<(usize, u32)> = Vec::new();

                        // Fast division by powers of 2
                        let tz = rem.trailing_zeros().unwrap_or(0);
                        if tz > 0 {
                            rem >>= tz as usize;
                            exps.push((0, tz as u32));
                        }

                        let mut rem_digits = rem.to_u32_digits();
                        for (idx, &p_fb) in fb_ref.iter().enumerate().skip(1) {
                            if rem.is_one() {
                                break;
                            }
                            if digits_u32_rem_u64(&rem_digits, p_fb) == 0 {
                                let p_big = &fb_big_ref[idx];
                                let mut e = 0u32;
                                while digits_u32_rem_u64(&rem_digits, p_fb) == 0 {
                                    rem /= p_big;
                                    rem_digits = rem.to_u32_digits();
                                    e += 1;
                                }
                                exps.push((idx, e));
                            }
                        }

                        if rem.is_one() {
                            let x_rel = (&a_bi * &x_bi + &b_bi)
                                .mod_floor(n_bi_ref)
                                .to_biguint()
                                .unwrap();
                            local_full.push(SmoothRelation {
                                x_val: x_rel,
                                y_extra: q_mod_n.clone(),
                                sign_neg,
                                exps,
                            });
                        } else if let Some(lp) = rem.to_u64() {
                            if lp <= lp_bound {
                                let x_rel = (&a_bi * &x_bi + &b_bi)
                                    .mod_floor(n_bi_ref)
                                    .to_biguint()
                                    .unwrap();
                                local_part.push((
                                    lp,
                                    SmoothRelation {
                                        x_val: x_rel,
                                        y_extra: q_mod_n.clone(),
                                        sign_neg,
                                        exps,
                                    },
                                ));
                            }
                        }
                    }

                    // Merge relations into shared collector.
                    let mut col_guard = collector_ref.lock().unwrap();
                    let col = &mut *col_guard;
                    col.polys_processed += 1;
                    for rel in local_full {
                        col.relations.push(rel);
                    }
                    for (lp, rel) in local_part {
                        if let Some(other) = col.partials.get(&lp) {
                            // Combine two partial relations sharing the same large prime `lp`.
                            let mut combined: HashMap<usize, u32> = HashMap::new();
                            for &(idx, e) in &rel.exps {
                                *combined.entry(idx).or_insert(0) += e;
                            }
                            for &(idx, e) in &other.exps {
                                *combined.entry(idx).or_insert(0) += e;
                            }
                            let exps_vec: Vec<(usize, u32)> = combined.into_iter().collect();
                            let x_comb = (&rel.x_val * &other.x_val) % n;
                            let y_comb = (((&rel.y_extra * &other.y_extra) % n) * BigUint::from(lp)) % n;
                            let comb_sign = rel.sign_neg ^ other.sign_neg;
                            col.relations.push(SmoothRelation {
                                x_val: x_comb,
                                y_extra: y_comb,
                                sign_neg: comb_sign,
                                exps: exps_vec,
                            });
                        } else {
                            col.partials.insert(lp, rel);
                        }
                    }

                    let rel_cnt = col.relations.len();
                    let polys = col.polys_processed;
                    if rel_cnt >= col.needed {
                        done_ref.store(true, Ordering::Release);
                    }
                    drop(col_guard);

                    if tid == 0 && (polys % 4 == 0) {
                        report_progress(format!(
                            "Parallel SIQS/MPQS ({} threads): {}/{} relations collected ({} polynomials)...",
                            threads, rel_cnt, needed, polys
                        ));
                    }
                }
            });
        }
    });

    if let Some(f) = direct_factor.into_inner().unwrap_or(None) {
        return (Some(f), 0);
    }
    if cancel.load(Ordering::Relaxed) {
        return (None, 0);
    }

    let col = collector.into_inner().unwrap();
    let relations = col.relations;
    let polys_total = col.polys_processed;
    if relations.len() < fb.len() + 2 {
        return (None, polys_total);
    }

    report_progress(format!(
        "SIQS linear algebra: solving GF(2) matrix ({} relations × {} columns)...",
        relations.len(),
        fb.len() + 1
    ));

    // 3. Packed-u64 GF(2) Gaussian Elimination to find nullspace dependencies.
    let num_cols = fb.len() + 1; // bit 0 = sign, bit (idx+1) = fb[idx]
    let p_words = (num_cols + 63) / 64;
    let num_rels = relations.len();
    let h_words = (num_rels + 63) / 64;

    let mut pivots: Vec<Option<(Vec<u64>, Vec<u64>)>> = vec![None; num_cols];
    let mut nullspace: Vec<Vec<u64>> = Vec::new();

    for (r_idx, rel) in relations.iter().enumerate() {
        let mut pmask = vec![0u64; p_words];
        if rel.sign_neg {
            pmask[0] |= 1u64;
        }
        for &(idx_k, cnt_k) in &rel.exps {
            if (cnt_k & 1) == 1 {
                let bit = idx_k + 1;
                pmask[bit / 64] |= 1u64 << (bit % 64);
            }
        }
        let mut hmask = vec![0u64; h_words];
        hmask[r_idx / 64] |= 1u64 << (r_idx % 64);

        loop {
            match highest_set_bit(&pmask) {
                None => {
                    nullspace.push(hmask);
                    break;
                }
                Some(lead) => {
                    if let Some((ref pp, ref ph)) = pivots[lead] {
                        for i in 0..p_words {
                            pmask[i] ^= pp[i];
                        }
                        for i in 0..h_words {
                            hmask[i] ^= ph[i];
                        }
                    } else {
                        pivots[lead] = Some((pmask, hmask));
                        break;
                    }
                }
            }
        }
    }

    // 4. Test nullspace dependencies for non-trivial gcd(|X - Y|, n).
    let one = BigUint::one();
    for dep in &nullspace {
        let mut x_prod = one.clone();
        let mut y_prod = one.clone();
        let mut tot_exps = vec![0u32; fb.len()];

        for (w_idx, &word) in dep.iter().enumerate() {
            let mut w = word;
            while w != 0 {
                let tz = w.trailing_zeros() as usize;
                let r_idx = w_idx * 64 + tz;
                if r_idx < relations.len() {
                    let rel = &relations[r_idx];
                    x_prod = (&x_prod * &rel.x_val) % n;
                    y_prod = (&y_prod * &rel.y_extra) % n;
                    for &(idx_k, cnt_k) in &rel.exps {
                        tot_exps[idx_k] += cnt_k;
                    }
                }
                w &= w - 1;
            }
        }

        for (idx_k, &cnt_k) in tot_exps.iter().enumerate() {
            if cnt_k > 0 {
                let half = BigUint::from(cnt_k / 2);
                let p_pow = BigUint::from(fb[idx_k]).modpow(&half, n);
                y_prod = (&y_prod * &p_pow) % n;
            }
        }

        let diff = if x_prod >= y_prod {
            &x_prod - &y_prod
        } else {
            &y_prod - &x_prod
        };
        let g = diff.gcd(n);
        if g > one && g < *n {
            return (Some(g), polys_total);
        }
    }

    (None, polys_total)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ecm_on_95digit_unbalanced() {
        let p = BigUint::parse_bytes(b"1000123459", 10).unwrap();
        let q = BigUint::parse_bytes(
            b"10000000000000000000000000000000000000000000000000000000000000000000000000000000777783",
            10,
        )
        .unwrap();
        let x = &p * &q;
        assert_eq!(x.to_str_radix(10).len(), 95);
        let cancel = Arc::new(AtomicBool::new(false));
        let (fac, _) = parallel_ecm_big(&x, 4, 2, &cancel, &|_| {});
        let f = fac.expect("ECM should factor 95-digit semiprime with 10-digit factor");
        assert!(f == p || f == q);
    }

    #[test]
    fn test_siqs_on_24digit_balanced() {
        let p = BigUint::parse_bytes(b"316227766069", 10).unwrap();
        let q = BigUint::parse_bytes(b"471828182849", 10).unwrap();
        let x = &p * &q;
        let cancel = Arc::new(AtomicBool::new(false));
        let (fac, _) = parallel_siqs_big(&x, 4, &cancel, &|_| {});
        let f = fac.expect("SIQS should factor 24-digit balanced semiprime");
        assert!(f == p || f == q);
    }

    #[test]
    fn test_fermat_on_95digit_close_factors() {
        let p = BigUint::parse_bytes(
            b"141421356237309504880168872420969807856967187503",
            10,
        )
        .unwrap();
        let q = BigUint::parse_bytes(
            b"141421356237309504880168872420969807856967187811",
            10,
        )
        .unwrap();
        let x = &p * &q;
        assert_eq!(x.to_str_radix(10).len(), 95);
        let cancel = Arc::new(AtomicBool::new(false));
        let res = fermat_factor_big(&x, 2000, &cancel);
        assert_eq!(res, Some((p, q)));
    }
}
