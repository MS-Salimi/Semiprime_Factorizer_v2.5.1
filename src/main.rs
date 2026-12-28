// =============================================================================
// File:            src/main.rs
// Purpose:         Application entry point for Semiprime Factorizer v2.5.1
//                  (Developer: MS_Salimi, Build Date: 2026-12-28). Launches the
//                  native eframe/egui desktop interface with the embedded
//                  Prism_2rays_3D window icon, or runs in interactive CLI mode
//                  when invoked with `--cli`.
// Structure:       1. Release Windows subsystem directive (suppresses terminal
//                     window in desktop mode while preserving test output).
//                  2. Embedded 64x64 RGBA icon loader (zero external image crate).
//                  3. Formatted interactive CLI runner (`run_cli`).
//                  4. `main()` dispatcher selecting GUI or CLI execution.
// Required Inputs: Optional `--cli` and `--deep-ecm` flags (or interactive GUI
//                  input up to 95+ digits); `assets/window_icon_64x64.rgba` at
//                  compile time.
// Final Output:    Launches the interactive desktop dashboard (or terminal
//                  session) computing and displaying stage-by-stage digit
//                  restrictions and exact prime factors (m, n).
// =============================================================================

#![allow(non_snake_case)]
#![cfg_attr(all(not(debug_assertions), not(test)), windows_subsystem = "windows")]

mod bigint_factor;
mod engine;
mod montgomery;
mod ui;

use std::io::{self, Write};
use std::sync::atomic::AtomicBool;
use std::sync::Arc;

use eframe::egui;
use num_bigint::BigUint;
use num_traits::Zero;

use crate::engine::{
    detected_thread_count, factor_k_digit_semiprime, format_big_commas, format_big_compact,
    format_digits_commas, format_number_masks, format_space, FactorizationReport,
};
use crate::ui::FactorizerApp;

/// Raw 64x64 RGBA icon bytes derived from `Prism_2rays_3D.ico` compiled into the binary.
const WINDOW_ICON_RGBA: &[u8] = include_bytes!("../assets/window_icon_64x64.rgba");

fn load_embedded_window_icon() -> Arc<egui::IconData> {
    Arc::new(egui::IconData {
        rgba: WINDOW_ICON_RGBA.to_vec(),
        width: 64,
        height: 64,
    })
}

fn print_cli_report(rep: &FactorizationReport) {
    let sep = "=".repeat(96);
    println!("\n{}", sep);
    println!(
        "Semiprime Factorizer v2.5.1 Report — x = {} ({} digits)",
        format_big_commas(&rep.x),
        rep.k
    );
    println!("Status:  {}", rep.status_message);
    println!("Layer:   {}", rep.arithmetic_layer);
    println!(
        "Method:  {} | Ops/Branches: {} | Threads: {} | Elapsed: {:.2} ms",
        rep.method_used,
        format_digits_commas(&rep.total_branches.to_string()),
        rep.threads_used,
        rep.elapsed_ms
    );
    if let (Some(m), Some(n)) = (&rep.m, &rep.n) {
        println!("Exact m: {} ({} digits)", format_big_commas(m), rep.dm.unwrap_or(0));
        println!("Exact n: {} ({} digits)", format_big_commas(n), rep.dn.unwrap_or(0));
    }
    println!("{}", sep);

    if !rep.stages.is_empty() {
        println!("\n--- Stage-by-Stage Digit Restriction Table ---");
        for st in &rep.stages {
            println!(
                "[Step {}] {}\n  Allowed Lengths : {}\n  m Digit Ranges  : {}\n  n Digit Ranges  : {}\n  Remaining Space : {} (Reduction: {:.4}%)\n  Deduction       : {}",
                st.step,
                st.title,
                st.allowed_lengths,
                st.m_digit_ranges,
                st.n_digit_ranges,
                format_space(st.remaining_space),
                st.reduction_pct,
                st.explanation
            );
            println!("{}", "-".repeat(96));
        }
    }

    if !rep.length_cases.is_empty() {
        println!("\n--- Candidate Digit-Length Cases (d_m, d_n) ---");
        for c in &rep.length_cases {
            let m_int = if !c.m_lo.is_zero() {
                format!("[{}, {}]", format_big_compact(&c.m_lo, 14), format_big_compact(&c.m_hi, 14))
            } else {
                "—".to_string()
            };
            let n_int = if !c.n_lo.is_zero() {
                format!("[{}, {}]", format_big_compact(&c.n_lo, 14), format_big_compact(&c.n_hi, 14))
            } else {
                "—".to_string()
            };
            println!(
                "  ({},{}) | {:16} | m ∈ {:22} | n ∈ {:22} | m_digits: {}",
                c.dm,
                c.dn,
                c.status,
                m_int,
                n_int,
                format_number_masks(&c.m_masks, "m")
            );
        }
    }
}

fn run_cli(deep_ecm: bool) {
    let threads = detected_thread_count();
    println!("Semiprime Factorizer v2.5.1 (MS_Salimi, 2026-12-28) — Interactive CLI ({} CPU threads)", threads);
    println!("Enter a positive k-digit semiprime (up to 95+ digits), or type 'q' to quit.");

    let stdin = io::stdin();
    let mut line = String::new();
    let cancel = Arc::new(AtomicBool::new(false));

    loop {
        print!("\nEnter semiprime x: ");
        let _ = io::stdout().flush();
        line.clear();
        if stdin.read_line(&mut line).unwrap_or(0) == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.eq_ignore_ascii_case("q")
            || trimmed.eq_ignore_ascii_case("quit")
            || trimmed.eq_ignore_ascii_case("exit")
        {
            break;
        }
        let cleaned: String = trimmed
            .chars()
            .filter(|c| !c.is_whitespace() && *c != ',' && *c != '_')
            .collect();
        match BigUint::parse_bytes(cleaned.as_bytes(), 10) {
            Some(x) => {
                let rep = factor_k_digit_semiprime(x, threads, deep_ecm, &cancel, &|upd| {
                    println!("  [{:.2}s] {}: {}", upd.elapsed_ms / 1000.0, upd.active_phase, upd.detail);
                });
                print_cli_report(&rep);
            }
            None => println!("Error: please enter a valid positive base-10 integer."),
        }
    }
}

fn main() -> eframe::Result<()> {
    if std::env::args().any(|arg| arg == "--cli") {
        let deep_ecm = std::env::args().any(|arg| arg == "--deep-ecm");
        run_cli(deep_ecm);
        return Ok(());
    }

    let native_options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_title("Semiprime Factorizer v2.5.1 — MS_Salimi")
            .with_inner_size([1300.0, 800.0])
            .with_min_inner_size([1000.0, 640.0])
            .with_icon(load_embedded_window_icon()),
        ..Default::default()
    };

    eframe::run_native(
        "Semiprime Factorizer v2.5.1",
        native_options,
        Box::new(|cc| Ok(Box::new(FactorizerApp::new(cc)))),
    )
}
