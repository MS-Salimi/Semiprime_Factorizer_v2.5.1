// =============================================================================
// File:            src/ui.rs
// Purpose:         Non-blocking interactive desktop graphical user interface
//                  for Semiprime Factorizer v2.5.1 built with eframe/egui and
//                  egui_extras. Executes factorization asynchronously in a
//                  background std::thread with live progress streaming and
//                  cooperative Cancel/Stop support.
// Structure:       1. Worker communication channel (`WorkerEvent`) and active
//                     GUI state (`FactorizerApp`, `ActiveTab`).
//                  2. Asynchronous background worker launcher (`start_worker`)
//                     and non-blocking channel polling (`poll_worker`).
//                  3. Top header (version 2.5.1, developer MS_Salimi, build
//                     date 2026-12-28, CPU thread count, Light/Dark mode, CSV
//                     export), wide multi-digit input box, Full / Step-by-Step
//                     controls, Cancel button, and 5d-to-95d curated presets.
//                  4. Live progress bar during background runs, 4 executive KPI
//                     summary cards, and 3 tabbed interactive tables (Stages,
//                     Digit-Length Cases, and Base-10 Hensel Lifting Trace).
//                  5. Bottom inspector panel showing full unabbreviated factors
//                     and selected-stage deductions.
// Required Inputs: Arbitrary-precision decimal integer x (1 to 95+ digits)
//                  entered by the user or selected via presets.
// Final Output:    Responsive desktop visualization of step-by-step digit
//                  restrictions, full prime factors (m, n), and optional CSV.
// =============================================================================

use std::fs::File;
use std::io::Write;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{mpsc, Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

use eframe::egui;
use egui_extras::{Column, TableBuilder};
use num_bigint::BigUint;
use num_traits::Zero;

use crate::engine::{
    detected_thread_count, factor_k_digit_semiprime, format_big_commas, format_big_compact,
    format_digits_commas, format_number_masks, format_space, FactorizationReport, ProgressUpdate,
};

/// Messages streamed from the background factorization thread to the GUI thread.
enum WorkerEvent {
    Progress(ProgressUpdate),
    Finished(Box<FactorizationReport>),
}

/// Active workspace table tab.
#[derive(Clone, Copy, PartialEq, Eq)]
enum ActiveTab {
    Stages,
    LengthCases,
    HenselTrace,
}

/// Main eframe/egui application state for Semiprime Factorizer v2.5.1.
pub struct FactorizerApp {
    input_text: String,
    report: Option<FactorizationReport>,
    visible_step_limit: usize,
    selected_stage_idx: Option<usize>,
    active_tab: ActiveTab,
    dark_mode: bool,
    cpu_threads: usize,
    pending_step_mode: bool,
    deep_ecm: bool,

    // Background execution state
    is_running: bool,
    run_started_at: Option<Instant>,
    cancel_flag: Arc<AtomicBool>,
    worker_rx: Option<mpsc::Receiver<WorkerEvent>>,
    live_progress: Option<ProgressUpdate>,

    // Status & notification banners
    status_banner: String,
    error_banner: Option<String>,
}

impl FactorizerApp {
    /// Creates application state, sets default light theme, and launches an
    /// immediate 5-digit demonstration (58,523 = 43 × 1,361).
    pub fn new(cc: &eframe::CreationContext<'_>) -> Self {
        cc.egui_ctx.set_visuals(egui::Visuals::light());
        let threads = detected_thread_count();
        let mut app = Self {
            input_text: "58523".to_string(),
            report: None,
            visible_step_limit: 0,
            selected_stage_idx: None,
            active_tab: ActiveTab::Stages,
            dark_mode: false,
            cpu_threads: threads,
            pending_step_mode: false,
            deep_ecm: false,
            is_running: false,
            run_started_at: None,
            cancel_flag: Arc::new(AtomicBool::new(false)),
            worker_rx: None,
            live_progress: None,
            status_banner: format!(
                "Ready ({} CPU threads detected). Enter any k-digit semiprime (up to 95+ digits).",
                threads
            ),
            error_banner: None,
        };
        app.start_worker(false);
        app
    }

    /// Parses input `x` and spawns a non-blocking background factorization thread.
    fn start_worker(&mut self, step_mode: bool) {
        if self.is_running {
            return;
        }
        let cleaned: String = self
            .input_text
            .chars()
            .filter(|c| !c.is_whitespace() && *c != ',' && *c != '_')
            .collect();

        if cleaned.is_empty() || !cleaned.chars().all(|c| c.is_ascii_digit()) {
            self.error_banner = Some(
                "Invalid input: please enter a positive base-10 integer containing digits 0-9."
                    .to_string(),
            );
            return;
        }

        let x = match BigUint::parse_bytes(cleaned.as_bytes(), 10) {
            Some(v) => v,
            None => {
                self.error_banner = Some("Failed to parse input as an integer.".to_string());
                return;
            }
        };

        self.error_banner = None;
        self.pending_step_mode = step_mode;
        self.is_running = true;
        self.run_started_at = Some(Instant::now());
        self.live_progress = Some(ProgressUpdate {
            active_phase: "Initializing".to_string(),
            detail: format!("Launching dual-layer engine on {}-digit input...", cleaned.len()),
            elapsed_ms: 0.0,
            threads_used: self.cpu_threads,
        });

        let cancel = Arc::new(AtomicBool::new(false));
        self.cancel_flag = Arc::clone(&cancel);

        let (tx, rx) = mpsc::channel::<WorkerEvent>();
        self.worker_rx = Some(rx);
        let threads = self.cpu_threads;
        let deep_ecm = self.deep_ecm;

        thread::spawn(move || {
            let tx_prog = Mutex::new(tx.clone());
            let rep = factor_k_digit_semiprime(x, threads, deep_ecm, &cancel, &move |upd| {
                if let Ok(guard) = tx_prog.lock() {
                    let _ = guard.send(WorkerEvent::Progress(upd));
                }
            });
            let _ = tx.send(WorkerEvent::Finished(Box::new(rep)));
        });
    }

    /// Requests cooperative cancellation of the active background factorization.
    fn request_cancel(&mut self) {
        if self.is_running {
            self.cancel_flag.store(true, Ordering::Relaxed);
            self.status_banner = "Cancellation requested — stopping worker threads...".to_string();
        }
    }

    /// Drains all pending messages from the background worker without blocking the UI.
    fn poll_worker(&mut self) {
        let mut finished_report: Option<FactorizationReport> = None;
        let mut disconnected = false;

        if let Some(rx) = &self.worker_rx {
            loop {
                match rx.try_recv() {
                    Ok(WorkerEvent::Progress(upd)) => {
                        self.live_progress = Some(upd);
                    }
                    Ok(WorkerEvent::Finished(rep)) => {
                        finished_report = Some(*rep);
                        break;
                    }
                    Err(mpsc::TryRecvError::Empty) => break,
                    Err(mpsc::TryRecvError::Disconnected) => {
                        disconnected = true;
                        break;
                    }
                }
            }
        }

        if let Some(rep) = finished_report {
            self.is_running = false;
            self.worker_rx = None;
            self.live_progress = None;
            let stage_count = rep.stages.len();
            self.visible_step_limit = if self.pending_step_mode && stage_count > 0 {
                1
            } else {
                stage_count
            };
            self.selected_stage_idx = if self.visible_step_limit > 0 {
                Some(self.visible_step_limit - 1)
            } else {
                None
            };
            self.status_banner = format!(
                "{}  |  {}  |  Method: {}",
                rep.status_message, rep.arithmetic_layer, rep.method_used
            );
            self.report = Some(rep);
        } else if disconnected {
            self.is_running = false;
            self.worker_rx = None;
            self.live_progress = None;
        }
    }

    /// Exports the stage-by-stage digit reduction table to a UTF-8 BOM CSV file.
    fn export_stages_csv(&mut self) {
        let rep = match &self.report {
            Some(r) if !r.stages.is_empty() => r,
            _ => {
                self.error_banner = Some("Run a factorization before exporting CSV.".to_string());
                return;
            }
        };

        let x_tag = {
            let s = rep.x.to_str_radix(10);
            if s.len() <= 20 {
                s
            } else {
                format!("{}d_{}", s.len(), &s[..10])
            }
        };
        let filename = format!("Semiprime_Factorizer_{}_stages.csv", x_tag);

        let write_result = (|| -> std::io::Result<()> {
            let mut file = File::create(&filename)?;
            file.write_all(&[0xEF, 0xBB, 0xBF])?;
            writeln!(
                file,
                "Step,Mathematical Rule / Stage,Allowed Lengths (d_m d_n),m Digit Ranges,n Digit Ranges,Remaining Space,Reduction (%),Explanation"
            )?;
            for st in &rep.stages {
                writeln!(
                    file,
                    "{},\"{}\",\"{}\",\"{}\",\"{}\",{:.0},{:.6}%,\"{}\"",
                    st.step,
                    st.title.replace('"', "\"\""),
                    st.allowed_lengths.replace('"', "\"\""),
                    st.m_digit_ranges.replace('"', "\"\""),
                    st.n_digit_ranges.replace('"', "\"\""),
                    st.remaining_space,
                    st.reduction_pct,
                    st.explanation.replace('"', "\"\""),
                )?;
            }
            Ok(())
        })();

        match write_result {
            Ok(()) => {
                self.error_banner = None;
                let abs_hint = std::env::current_dir()
                    .map(|p| p.join(&filename).display().to_string())
                    .unwrap_or(filename);
                self.status_banner = format!("CSV report exported successfully to: {}", abs_hint);
            }
            Err(err) => {
                self.error_banner = Some(format!("Failed to export CSV: {}", err));
            }
        }
    }

    /// Renders a styled KPI summary card.
    fn render_kpi_card(&self, ui: &mut egui::Ui, label: &str, value: &str, accent: egui::Color32) {
        let (bg, border, lbl_col) = if self.dark_mode {
            (
                egui::Color32::from_rgb(30, 41, 59),
                egui::Color32::from_rgb(51, 65, 85),
                egui::Color32::from_rgb(148, 163, 184),
            )
        } else {
            (
                egui::Color32::from_rgb(255, 255, 255),
                egui::Color32::from_rgb(203, 213, 225),
                egui::Color32::from_rgb(71, 85, 105),
            )
        };

        egui::Frame::none()
            .fill(bg)
            .rounding(egui::Rounding::same(6.0))
            .inner_margin(egui::Margin::same(10.0))
            .stroke(egui::Stroke::new(1.0_f32, border))
            .show(ui, |ui| {
                ui.set_min_width(ui.available_width());
                ui.label(egui::RichText::new(label).size(10.5).strong().color(lbl_col));
                ui.add_space(2.0);
                ui.label(egui::RichText::new(value).size(13.5).strong().color(accent));
            });
    }

    /// Renders Tab 1: Stage-by-Stage Digit Reduction Table.
    fn render_stages_table(&mut self, ui: &mut egui::Ui) {
        let stages_snapshot = match &self.report {
            Some(rep) => {
                let limit = self.visible_step_limit.min(rep.stages.len());
                rep.stages[..limit].to_vec()
            }
            None => return,
        };

        let mut clicked_row: Option<usize> = None;
        let selected = self.selected_stage_idx;

        ui.push_id("stages_table_v25", |ui| {
            egui::ScrollArea::horizontal().show(ui, |ui| {
                TableBuilder::new(ui)
                    .striped(true)
                    .resizable(true)
                    .sense(egui::Sense::click())
                    .cell_layout(egui::Layout::left_to_right(egui::Align::Center))
                    .column(Column::exact(46.0))
                    .column(Column::initial(225.0).at_least(150.0))
                    .column(Column::initial(155.0).at_least(100.0))
                    .column(Column::initial(265.0).at_least(170.0))
                    .column(Column::initial(265.0).at_least(170.0))
                    .column(Column::initial(125.0).at_least(95.0))
                    .column(Column::initial(125.0).at_least(110.0))
                    .column(Column::remainder().at_least(240.0))
                    .header(26.0, |mut header| {
                        header.col(|ui| { ui.strong("Step"); });
                        header.col(|ui| { ui.strong("Mathematical Rule / Stage"); });
                        header.col(|ui| { ui.strong("Allowed (d_m, d_n)"); });
                        header.col(|ui| { ui.strong("m Digit Ranges (MSD -> Units)"); });
                        header.col(|ui| { ui.strong("n Digit Ranges (MSD -> Units)"); });
                        header.col(|ui| { ui.strong("Remaining Space"); });
                        header.col(|ui| { ui.strong("Reduction"); });
                        header.col(|ui| { ui.strong("Deduction & Notes"); });
                    })
                    .body(|mut body| {
                        for (idx, st) in stages_snapshot.iter().enumerate() {
                            let is_final = (st.remaining_space - 1.0).abs() < 0.5;
                            body.row(30.0, |mut row| {
                                row.set_selected(selected == Some(idx));
                                row.col(|ui| { ui.monospace(st.step.to_string()); });
                                row.col(|ui| {
                                    if is_final {
                                        ui.label(
                                            egui::RichText::new(&st.title)
                                                .strong()
                                                .color(egui::Color32::from_rgb(22, 163, 74)),
                                        );
                                    } else {
                                        ui.label(&st.title);
                                    }
                                });
                                row.col(|ui| { ui.monospace(&st.allowed_lengths); });
                                row.col(|ui| { ui.monospace(&st.m_digit_ranges); });
                                row.col(|ui| { ui.monospace(&st.n_digit_ranges); });
                                row.col(|ui| { ui.monospace(format_space(st.remaining_space)); });
                                row.col(|ui| {
                                    let frac = (st.reduction_pct / 100.0).clamp(0.0, 1.0) as f32;
                                    ui.add(
                                        egui::ProgressBar::new(frac)
                                            .text(format!("{:.2}%", st.reduction_pct))
                                            .desired_width(110.0),
                                    );
                                });
                                row.col(|ui| { ui.label(&st.explanation); });

                                if row.response().clicked() {
                                    clicked_row = Some(idx);
                                }
                            });
                        }
                    });
            });
        });

        if let Some(idx) = clicked_row {
            self.selected_stage_idx = Some(idx);
        }
    }

    /// Renders Tab 2: Candidate Digit-Length Cases (d_m, d_n) & Interval Bounds.
    fn render_cases_table(&self, ui: &mut egui::Ui) {
        let cases = match &self.report {
            Some(rep) => &rep.length_cases,
            None => return,
        };

        ui.push_id("cases_table_v25", |ui| {
            egui::ScrollArea::horizontal().show(ui, |ui| {
                TableBuilder::new(ui)
                    .striped(true)
                    .resizable(true)
                    .cell_layout(egui::Layout::left_to_right(egui::Align::Center))
                    .column(Column::exact(95.0))
                    .column(Column::initial(130.0).at_least(100.0))
                    .column(Column::initial(195.0).at_least(130.0))
                    .column(Column::initial(195.0).at_least(130.0))
                    .column(Column::initial(250.0).at_least(170.0))
                    .column(Column::initial(250.0).at_least(170.0))
                    .column(Column::exact(105.0))
                    .column(Column::remainder().at_least(200.0))
                    .header(26.0, |mut header| {
                        header.col(|ui| { ui.strong("(d_m, d_n)"); });
                        header.col(|ui| { ui.strong("Status"); });
                        header.col(|ui| { ui.strong("m Interval"); });
                        header.col(|ui| { ui.strong("n Interval"); });
                        header.col(|ui| { ui.strong("m Allowed Digits"); });
                        header.col(|ui| { ui.strong("n Allowed Digits"); });
                        header.col(|ui| { ui.strong("Branches"); });
                        header.col(|ui| { ui.strong("Notes"); });
                    })
                    .body(|mut body| {
                        for c in cases {
                            let status_color = if c.status.contains("Solution") {
                                egui::Color32::from_rgb(22, 163, 74)
                            } else if c.status.contains("Eliminated") {
                                egui::Color32::from_rgb(220, 38, 38)
                            } else {
                                egui::Color32::from_rgb(37, 99, 235)
                            };
                            let m_int = if !c.m_lo.is_zero() {
                                format!(
                                    "[{}, {}]",
                                    format_big_compact(&c.m_lo, 14),
                                    format_big_compact(&c.m_hi, 14)
                                )
                            } else {
                                "—".to_string()
                            };
                            let n_int = if !c.n_lo.is_zero() {
                                format!(
                                    "[{}, {}]",
                                    format_big_compact(&c.n_lo, 14),
                                    format_big_compact(&c.n_hi, 14)
                                )
                            } else {
                                "—".to_string()
                            };

                            body.row(28.0, |mut row| {
                                row.col(|ui| { ui.monospace(format!("({}, {})", c.dm, c.dn)); });
                                row.col(|ui| {
                                    ui.label(egui::RichText::new(&c.status).strong().color(status_color));
                                });
                                row.col(|ui| { ui.monospace(&m_int); });
                                row.col(|ui| { ui.monospace(&n_int); });
                                row.col(|ui| { ui.monospace(format_number_masks(&c.m_masks, "m")); });
                                row.col(|ui| { ui.monospace(format_number_masks(&c.n_masks, "n")); });
                                row.col(|ui| {
                                    ui.monospace(format_digits_commas(&c.branches_checked.to_string()));
                                });
                                row.col(|ui| { ui.label(&c.note); });
                            });
                        }
                    });
            });
        });
    }

    /// Renders Tab 3: Base-10 Hensel Lifting Column-by-Column Verification Trace.
    fn render_hensel_table(&self, ui: &mut egui::Ui) {
        let trace = match &self.report {
            Some(rep) => &rep.lifting_trace,
            None => return,
        };

        if trace.is_empty() {
            ui.centered_and_justified(|ui| {
                ui.label("No lifting trace available for this input.");
            });
            return;
        }

        ui.push_id("hensel_table_v25", |ui| {
            egui::ScrollArea::horizontal().show(ui, |ui| {
                TableBuilder::new(ui)
                    .striped(true)
                    .resizable(true)
                    .cell_layout(egui::Layout::left_to_right(egui::Align::Center))
                    .column(Column::initial(165.0).at_least(130.0))
                    .column(Column::exact(60.0))
                    .column(Column::exact(60.0))
                    .column(Column::exact(60.0))
                    .column(Column::exact(95.0))
                    .column(Column::initial(200.0).at_least(130.0))
                    .column(Column::initial(200.0).at_least(130.0))
                    .column(Column::remainder().at_least(160.0))
                    .header(26.0, |mut header| {
                        header.col(|ui| { ui.strong("Decimal Place"); });
                        header.col(|ui| { ui.strong("x_j"); });
                        header.col(|ui| { ui.strong("m_j"); });
                        header.col(|ui| { ui.strong("n_j"); });
                        header.col(|ui| { ui.strong("Carry Out"); });
                        header.col(|ui| { ui.strong("Partial m (mod 10^(j+1))"); });
                        header.col(|ui| { ui.strong("Partial n (mod 10^(j+1))"); });
                        header.col(|ui| { ui.strong("Modular Check"); });
                    })
                    .body(|mut body| {
                        for st in trace {
                            body.row(28.0, |mut row| {
                                row.col(|ui| { ui.label(&st.place_name); });
                                row.col(|ui| { ui.monospace(st.xj.to_string()); });
                                row.col(|ui| { ui.monospace(st.mj.to_string()); });
                                row.col(|ui| { ui.monospace(st.nj.to_string()); });
                                row.col(|ui| { ui.monospace(st.carry_out.to_string()); });
                                row.col(|ui| { ui.monospace(&st.partial_m); });
                                row.col(|ui| { ui.monospace(&st.partial_n); });
                                row.col(|ui| {
                                    let col = if st.mod_check.starts_with("OK") {
                                        egui::Color32::from_rgb(22, 163, 74)
                                    } else {
                                        egui::Color32::from_rgb(220, 38, 38)
                                    };
                                    ui.label(egui::RichText::new(&st.mod_check).strong().color(col));
                                });
                            });
                        }
                    });
            });
        });
    }
}

impl eframe::App for FactorizerApp {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        self.poll_worker();
        if self.is_running {
            ctx.request_repaint_after(Duration::from_millis(50));
        }

        // =====================================================================
        // Top Header & Controls Panel
        // =====================================================================
        egui::TopBottomPanel::top("top_controls_v25").show(ctx, |ui| {
            ui.add_space(6.0);
            ui.horizontal(|ui| {
                ui.vertical(|ui| {
                    ui.label(
                        egui::RichText::new("Semiprime Factorizer  v2.5.1")
                            .size(18.0)
                            .strong(),
                    );
                    ui.label(
                        egui::RichText::new(format!(
                            "Developer: MS_Salimi  |  Build: 2026-12-28  |  Dual-Layer Pure Rust (128-bit Montgomery + 5-Tier ECM + Tuned 65d SIQS)  |  {} CPU Threads",
                            self.cpu_threads
                        ))
                        .size(11.0)
                        .weak(),
                    );
                });

                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    let theme_lbl = if self.dark_mode { "Light Mode" } else { "Dark Mode" };
                    if ui.button(theme_lbl).clicked() {
                        self.dark_mode = !self.dark_mode;
                        ctx.set_visuals(if self.dark_mode {
                            egui::Visuals::dark()
                        } else {
                            egui::Visuals::light()
                        });
                    }
                    if ui.add_enabled(!self.is_running, egui::Button::new("Export CSV")).clicked() {
                        self.export_stages_csv();
                    }
                    ui.add_enabled_ui(!self.is_running, |ui| {
                        ui.checkbox(&mut self.deep_ecm, "Deep ECM (5 Tiers)")
                            .on_hover_text(
                                "Force all 5 ECM tiers (up to B1=250,000, B2=1,100,000, 384 total curves) even on 40..65-digit numbers to target 20-24 digit unbalanced factors before SIQS.",
                            );
                    });
                });
            });

            ui.add_space(5.0);
            ui.separator();
            ui.add_space(5.0);

            // Input bar and action buttons
            let mut trigger_full = false;
            let mut trigger_step = false;

            ui.horizontal(|ui| {
                ui.strong("Semiprime x:");
                let resp = ui.add_enabled(
                    !self.is_running,
                    egui::TextEdit::singleline(&mut self.input_text)
                        .desired_width(460.0)
                        .font(egui::TextStyle::Monospace)
                        .hint_text("Enter positive k-digit semiprime (1 to 95+ digits)..."),
                );
                if !self.is_running
                    && resp.lost_focus()
                    && ui.input(|i| i.key_pressed(egui::Key::Enter))
                {
                    trigger_full = true;
                }

                if ui
                    .add_enabled(!self.is_running, egui::Button::new("Factorize (Full)"))
                    .clicked()
                {
                    trigger_full = true;
                }
                if ui
                    .add_enabled(!self.is_running, egui::Button::new("Start Step-by-Step"))
                    .clicked()
                {
                    trigger_step = true;
                }

                if self.is_running {
                    let cancel_btn = egui::Button::new(
                        egui::RichText::new("Cancel / Stop")
                            .strong()
                            .color(egui::Color32::WHITE),
                    )
                    .fill(egui::Color32::from_rgb(220, 38, 38));
                    if ui.add(cancel_btn).clicked() {
                        self.request_cancel();
                    }
                } else {
                    let total_stages = self.report.as_ref().map_or(0, |r| r.stages.len());
                    let can_prev = self.visible_step_limit > 1;
                    let can_next = self.visible_step_limit < total_stages;
                    if ui.add_enabled(can_prev, egui::Button::new("< Prev Step")).clicked() {
                        self.visible_step_limit -= 1;
                        self.selected_stage_idx = Some(self.visible_step_limit - 1);
                    }
                    if ui.add_enabled(can_next, egui::Button::new("Next Step >")).clicked() {
                        self.visible_step_limit += 1;
                        self.selected_stage_idx = Some(self.visible_step_limit - 1);
                    }
                    if total_stages > 0 {
                        ui.monospace(format!("Stages {}/{}", self.visible_step_limit, total_stages));
                    }
                }
            });

            if trigger_full {
                self.start_worker(false);
            } else if trigger_step {
                self.start_worker(true);
            }

            // Curated presets showcasing Layer 1 (Montgomery u128) & Layer 2 (BigUint ECM/SIQS/Fermat)
            ui.add_space(4.0);
            let mut preset_clicked: Option<&str> = None;
            ui.horizontal_wrapped(|ui| {
                ui.label(egui::RichText::new("Presets:").weak());
                let presets: &[(&str, &str)] = &[
                    ("5d (2×4)", "58523"),
                    ("5d Hard (3×3)", "97319"),
                    ("12d Hensel", "100001299949"),
                    ("24d Montgomery Rho", "149205172230734929950581"),
                    ("32d SIQS", "14822919529853774113907810369401"),
                    ("42d BigUint SIQS", "148229195298531535438057708755171165341299"),
                    (
                        "95d Unbalanced (ECM)",
                        "10001234590000000000000000000000000000000000000000000000000000000000000000000000777879024311397",
                    ),
                    (
                        "95d Close (Fermat)",
                        "20000000000000000000000000000000000000000000033744604310577857185279898728992905118747853125933",
                    ),
                ];
                ui.add_enabled_ui(!self.is_running, |ui| {
                    for &(label, val) in presets {
                        if ui.small_button(label).clicked() {
                            preset_clicked = Some(val);
                        }
                    }
                });
            });

            if let Some(val) = preset_clicked {
                self.input_text = val.to_string();
                self.start_worker(false);
            }

            // Live background progress strip
            if self.is_running {
                ui.add_space(4.0);
                let elapsed_s = self
                    .run_started_at
                    .map(|t| t.elapsed().as_secs_f64())
                    .unwrap_or(0.0);
                let (phase, detail) = match &self.live_progress {
                    Some(p) => (p.active_phase.as_str(), p.detail.as_str()),
                    None => ("Running", "Working in background thread..."),
                };
                ui.horizontal(|ui| {
                    ui.spinner();
                    ui.label(
                        egui::RichText::new(format!("[{:.2}s] {}: {}", elapsed_s, phase, detail))
                            .strong()
                            .color(egui::Color32::from_rgb(37, 99, 235)),
                    );
                });
            }

            if let Some(err) = &self.error_banner {
                ui.add_space(4.0);
                ui.label(
                    egui::RichText::new(err)
                        .strong()
                        .color(egui::Color32::from_rgb(220, 38, 38)),
                );
            }

            ui.add_space(5.0);
        });

        // =====================================================================
        // Bottom Inspector Panel (Unabbreviated Factors + Selected Stage Details)
        // =====================================================================
        egui::TopBottomPanel::bottom("bottom_inspector_v25")
            .resizable(true)
            .min_height(104.0)
            .show(ctx, |ui| {
                ui.add_space(4.0);
                ui.strong("Full Exact Factors & Selected Stage Inspector");
                ui.separator();

                let mut lines: Vec<String> = Vec::new();
                if let Some(rep) = &self.report {
                    if let (Some(m), Some(n)) = (&rep.m, &rep.n) {
                        lines.push(format!(
                            "EXACT FACTORS:  m = {} ({} digits)   ×   n = {} ({} digits)",
                            format_big_commas(m),
                            rep.dm.unwrap_or(0),
                            format_big_commas(n),
                            rep.dn.unwrap_or(0)
                        ));
                    }
                    if let Some(idx) = self.selected_stage_idx {
                        if let Some(st) = rep.stages.get(idx) {
                            lines.push(format!(
                                "[Step {} — {}]  |  Allowed Lengths: {}  |  Remaining Space: {} (Reduction: {:.4}%)",
                                st.step,
                                st.title,
                                st.allowed_lengths,
                                format_space(st.remaining_space),
                                st.reduction_pct
                            ));
                            lines.push(format!("m Digit Ranges: {}", st.m_digit_ranges));
                            lines.push(format!("n Digit Ranges: {}", st.n_digit_ranges));
                            lines.push(format!("Deduction:      {}", st.explanation));
                        }
                    } else {
                        lines.push(self.status_banner.clone());
                    }
                } else {
                    lines.push(self.status_banner.clone());
                }

                let combined = lines.join("\n");
                egui::ScrollArea::vertical().show(ui, |ui| {
                    ui.monospace(&combined);
                });
                ui.add_space(4.0);
            });

        // =====================================================================
        // Central Panel: KPI Summary Cards + Tabbed Tables
        // =====================================================================
        egui::CentralPanel::default().show(ctx, |ui| {
            if let Some(rep) = &self.report {
                let (status_val, status_col) = if rep.cancelled {
                    ("Cancelled", egui::Color32::from_rgb(217, 119, 6))
                } else if rep.is_valid_semiprime {
                    ("Valid Semiprime", egui::Color32::from_rgb(22, 163, 74))
                } else {
                    ("Not a Semiprime", egui::Color32::from_rgb(220, 38, 38))
                };

                let factors_val = match (&rep.m, &rep.n) {
                    (Some(m), Some(n)) => format!(
                        "{} × {}",
                        format_big_compact(m, 14),
                        format_big_compact(n, 14)
                    ),
                    _ => "Not Found".to_string(),
                };
                let lengths_val = match (rep.dm, rep.dn) {
                    (Some(dm), Some(dn)) => format!("k = {} -> ({}d, {}d)", rep.k, dm, dn),
                    _ => format!("k = {}", rep.k),
                };
                let perf_val = format!(
                    "{} ops | {:.2} ms | {}T",
                    format_digits_commas(&rep.total_branches.to_string()),
                    rep.elapsed_ms,
                    rep.threads_used
                );
                let primary_col = if self.dark_mode {
                    egui::Color32::from_rgb(241, 245, 249)
                } else {
                    egui::Color32::from_rgb(15, 23, 42)
                };

                ui.columns(4, |cols| {
                    self.render_kpi_card(&mut cols[0], "STATUS", status_val, status_col);
                    self.render_kpi_card(&mut cols[1], "PRIME FACTORS (m × n)", &factors_val, primary_col);
                    self.render_kpi_card(&mut cols[2], "DIGIT LENGTHS (k -> d_m, d_n)", &lengths_val, primary_col);
                    self.render_kpi_card(&mut cols[3], "OPS / RUNTIME / THREADS", &perf_val, primary_col);
                });
                ui.add_space(6.0);
            }

            ui.horizontal(|ui| {
                ui.selectable_value(
                    &mut self.active_tab,
                    ActiveTab::Stages,
                    "1. Stage-by-Stage Digit Reduction",
                );
                ui.selectable_value(
                    &mut self.active_tab,
                    ActiveTab::LengthCases,
                    "2. Digit-Length Cases (d_m, d_n) & Bounds",
                );
                ui.selectable_value(
                    &mut self.active_tab,
                    ActiveTab::HenselTrace,
                    "3. Base-10 Hensel Lifting Trace",
                );
            });
            ui.separator();
            ui.add_space(4.0);

            match self.active_tab {
                ActiveTab::Stages => self.render_stages_table(ui),
                ActiveTab::LengthCases => self.render_cases_table(ui),
                ActiveTab::HenselTrace => self.render_hensel_table(ui),
            }
        });
    }
}
