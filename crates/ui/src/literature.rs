//! Read-only Local Semantic Literature Search Panel (`egui 0.37`) driven purely by
//! `$CRAFT_DATA_DIR/literature_sources.json` (zero hardcoded paths, zero private coupling).
//!
//! Supports:
//! - Read-only SQLite FTS5 search (`sqlite3 -readonly -json`) over configured fragment indices
//!   (`indice_sqlite`) and structured literature card indices (`fichas_sqlite`);
//! - Optional local hybrid dense+BM25 CLI (`artsem_bin`) when configured in `literature_sources.json`.

use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::{Arc, Mutex};

use craftbio_report::craft_data_dir;
use craftbio_sandbox::{DEFAULT_MAX_FILE_BYTES, PathSandbox};
use egui::{Color32, RichText, Ui};
use serde::{Deserialize, Serialize};

use crate::chrome::{badge, section_card};
use crate::theme::{SemanticColors, ThemeMode};

/// Runtime configuration loaded from `$CRAFT_DATA_DIR/literature_sources.json`.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct LocalLiteratureConfig {
    #[serde(default)]
    pub schema_version: String,
    #[serde(default)]
    pub indice_sqlite: Option<String>,
    #[serde(default)]
    pub fichas_sqlite: Option<String>,
    #[serde(default)]
    pub artsem_bin: Option<String>,
    #[serde(default)]
    pub description: String,
}

/// One matched literature fragment or structured paper card.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct LiteratureHit {
    pub source_db: String,
    pub doc_id: String,
    pub title: String,
    pub year: Option<i64>,
    pub journal: String,
    pub collection_or_section: String,
    pub doi: String,
    pub cohort_or_author: String,
    pub snippet: String,
    pub score_label: String,
}

/// Result payload produced asynchronously by a local read-only literature query.
#[derive(Debug, Clone, Default)]
pub struct LiteratureSearchOutcome {
    pub query: String,
    pub engine: String,
    pub indice_hits: Vec<LiteratureHit>,
    pub fichas_hits: Vec<LiteratureHit>,
    pub warnings: Vec<String>,
}

/// Interactive state for the CraftBio Local Semantic Literature Search tab.
pub struct LiteratureSearchState {
    pub config: LocalLiteratureConfig,
    pub config_path: PathBuf,
    pub query: String,
    pub collection_filter: String,
    pub use_hybrid_cli: bool,
    pub limit: usize,
    pub searching: bool,
    pub last_outcome: Option<LiteratureSearchOutcome>,
    pending: Arc<Mutex<Option<LiteratureSearchOutcome>>>,
}

impl Default for LiteratureSearchState {
    fn default() -> Self {
        Self::load_local()
    }
}

impl LiteratureSearchState {
    /// Load `$CRAFT_DATA_DIR/literature_sources.json` via `PathSandbox`.
    #[must_use]
    pub fn load_local() -> Self {
        let config_path = craft_data_dir().join("literature_sources.json");
        let config = load_literature_config_from(&config_path);
        Self {
            config,
            config_path,
            query: String::new(),
            collection_filter: String::new(),
            use_hybrid_cli: false,
            limit: 8,
            searching: false,
            last_outcome: None,
            pending: Arc::new(Mutex::new(None)),
        }
    }

    /// Re-read `$CRAFT_DATA_DIR/literature_sources.json` from disk.
    pub fn reload_config(&mut self) {
        self.config = load_literature_config_from(&self.config_path);
    }

    /// True if either `indice_sqlite` or `fichas_sqlite` points to an existing file on disk.
    #[must_use]
    pub fn has_configured_sources(&self) -> bool {
        self.indice_present() || self.fichas_present()
    }

    #[must_use]
    pub fn indice_present(&self) -> bool {
        self.config
            .indice_sqlite
            .as_deref()
            .is_some_and(|p| Path::new(p).is_file())
    }

    #[must_use]
    pub fn fichas_present(&self) -> bool {
        self.config
            .fichas_sqlite
            .as_deref()
            .is_some_and(|p| Path::new(p).is_file())
    }

    #[must_use]
    pub fn hybrid_cli_present(&self) -> bool {
        self.config
            .artsem_bin
            .as_deref()
            .is_some_and(|p| Path::new(p).is_file())
    }

    /// Poll background worker thread for a finished literature search.
    pub fn poll(&mut self) {
        if let Ok(mut slot) = self.pending.lock()
            && let Some(outcome) = slot.take()
        {
            self.last_outcome = Some(outcome);
            self.searching = false;
        }
    }

    /// Launch a non-blocking read-only search in a background thread and request repaint on completion.
    pub fn trigger_search(&mut self, ctx: &egui::Context) {
        let q = self.query.trim().to_string();
        if q.is_empty() || self.searching {
            return;
        }
        self.searching = true;
        let cfg = self.config.clone();
        let col_filter = self.collection_filter.trim().to_string();
        let hybrid = self.use_hybrid_cli;
        let limit = self.limit.clamp(1, 30);
        let slot = Arc::clone(&self.pending);
        let repaint_ctx = ctx.clone();

        std::thread::spawn(move || {
            let outcome = run_readonly_literature_search(&cfg, &q, &col_filter, hybrid, limit);
            if let Ok(mut guard) = slot.lock() {
                *guard = Some(outcome);
            }
            repaint_ctx.request_repaint();
        });
    }
}

/// Load a `literature_sources.json` configuration file safely through `PathSandbox`.
#[must_use]
pub fn load_literature_config_from(path: &Path) -> LocalLiteratureConfig {
    let Some(parent) = path.parent() else {
        return LocalLiteratureConfig::default();
    };
    let Some(file_name) = path.file_name() else {
        return LocalLiteratureConfig::default();
    };
    if !path.is_file() {
        return LocalLiteratureConfig::default();
    }
    let Ok(sb) = PathSandbox::new(Some(parent.to_path_buf()), None, DEFAULT_MAX_FILE_BYTES) else {
        return LocalLiteratureConfig::default();
    };
    let Ok(raw) = sb.read_string(Path::new(file_name)) else {
        return LocalLiteratureConfig::default();
    };
    serde_json::from_str::<LocalLiteratureConfig>(&raw).unwrap_or_default()
}

/// Sanitize a free-text query into strictly safe FTS5 `"token" OR "token"` terms
/// containing only alphanumeric / underscore / hyphen characters (zero SQL injection surface).
#[must_use]
pub fn sanitize_fts5_terms(raw: &str) -> String {
    let mut tokens = Vec::new();
    let mut cur = String::new();
    for ch in raw.chars() {
        if ch.is_alphanumeric() || ch == '_' || ch == '-' {
            cur.push(ch);
        } else if !cur.is_empty() {
            tokens.push(std::mem::take(&mut cur));
        }
    }
    if !cur.is_empty() {
        tokens.push(cur);
    }
    tokens.truncate(12);
    if tokens.is_empty() {
        return String::new();
    }
    tokens
        .into_iter()
        .map(|t| format!("\"{t}\""))
        .collect::<Vec<_>>()
        .join(" OR ")
}

fn sanitize_identifier_token(raw: &str) -> String {
    raw.chars()
        .filter(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '-'))
        .take(32)
        .collect()
}

fn json_str(v: &serde_json::Value, key: &str) -> String {
    v.get(key)
        .and_then(|x| x.as_str())
        .map(str::trim)
        .unwrap_or_default()
        .to_string()
}

fn json_i64(v: &serde_json::Value, key: &str) -> Option<i64> {
    v.get(key).and_then(|x| {
        x.as_i64()
            .or_else(|| x.as_str().and_then(|s| s.parse::<i64>().ok()))
    })
}

fn run_sqlite_json_query(db_path: &Path, sql: &str) -> Result<Vec<serde_json::Value>, String> {
    let out = Command::new("sqlite3")
        .arg("-readonly")
        .arg("-json")
        .arg(db_path)
        .arg(sql)
        .output()
        .map_err(|e| format!("failed to invoke sqlite3: {e}"))?;
    if !out.status.success() {
        let stderr = String::from_utf8_lossy(&out.stderr);
        return Err(format!("sqlite3 error: {}", stderr.trim()));
    }
    let stdout = String::from_utf8_lossy(&out.stdout);
    let trimmed = stdout.trim();
    if trimmed.is_empty() {
        return Ok(Vec::new());
    }
    serde_json::from_str::<Vec<serde_json::Value>>(trimmed)
        .map_err(|e| format!("failed to parse sqlite3 JSON: {e}"))
}

fn run_readonly_literature_search(
    cfg: &LocalLiteratureConfig,
    query: &str,
    collection_filter: &str,
    use_hybrid: bool,
    limit: usize,
) -> LiteratureSearchOutcome {
    let mut outcome = LiteratureSearchOutcome {
        query: query.to_string(),
        engine: "sqlite3_fts5_readonly".to_string(),
        indice_hits: Vec::new(),
        fichas_hits: Vec::new(),
        warnings: Vec::new(),
    };

    let fts_expr = sanitize_fts5_terms(query);
    if fts_expr.is_empty() {
        outcome
            .warnings
            .push("Query contains no searchable alphanumeric tokens.".to_string());
        return outcome;
    }
    let safe_col = sanitize_identifier_token(collection_filter);

    // 1. Optional local hybrid semantic CLI when explicitly toggled on & configured
    if use_hybrid
        && let Some(ref bin) = cfg.artsem_bin
        && Path::new(bin).is_file()
    {
        let mut cmd = Command::new(bin);
        cmd.args(["buscar", query, "--n", &limit.to_string(), "--json"]);
        if !safe_col.is_empty() {
            cmd.args(["--coleccion", &safe_col]);
        }
        match cmd.output() {
            Ok(out) if out.status.success() => {
                let raw = String::from_utf8_lossy(&out.stdout);
                if let Ok(parsed) = serde_json::from_str::<serde_json::Value>(raw.trim()) {
                    let arr = parsed
                        .as_array()
                        .or_else(|| parsed.get("resultados").and_then(|v| v.as_array()))
                        .or_else(|| parsed.get("hits").and_then(|v| v.as_array()));
                    if let Some(rows) = arr {
                        for r in rows.iter().take(limit) {
                            let snip = json_str(r, "texto");
                            let snip = if snip.is_empty() {
                                json_str(r, "fragmento")
                            } else {
                                snip
                            };
                            let snip = if snip.is_empty() {
                                json_str(r, "snippet")
                            } else {
                                snip
                            };
                            let score = r
                                .get("puntuacion")
                                .or_else(|| r.get("score"))
                                .and_then(serde_json::Value::as_f64)
                                .map_or_else(String::new, |s| format!("RRF {s:.3}"));
                            outcome.indice_hits.push(LiteratureHit {
                                source_db: "indice.sqlite (hybrid RRF)".to_string(),
                                doc_id: json_str(r, "id"),
                                title: json_str(r, "titulo"),
                                year: json_i64(r, "anio"),
                                journal: json_str(r, "revista"),
                                collection_or_section: format!(
                                    "{} · {}",
                                    json_str(r, "coleccion"),
                                    json_str(r, "ubicacion")
                                ),
                                doi: String::new(),
                                cohort_or_author: json_str(r, "primer_autor"),
                                snippet: snip.chars().take(360).collect(),
                                score_label: score,
                            });
                        }
                        outcome.engine = "hybrid_vector_bm25_rrf".to_string();
                    }
                }
            }
            Ok(out) => outcome.warnings.push(format!(
                "Hybrid CLI returned exit {:?}; falling back to read-only FTS5.",
                out.status.code()
            )),
            Err(e) => outcome
                .warnings
                .push(format!("Hybrid CLI unavailable ({e}); falling back to FTS5.")),
        }
    }

    // 2. Direct read-only FTS5 query on `indice_sqlite`
    if outcome.indice_hits.is_empty() {
        if let Some(ref idx) = cfg.indice_sqlite
            && Path::new(idx).is_file()
        {
            let col_clause = if safe_col.is_empty() {
                String::new()
            } else {
                format!(" AND LOWER(d.coleccion) = LOWER('{safe_col}')")
            };
            // `fts_expr` contains only alphanumeric/_/- wrapped in double quotes, never `'`.
            let sql = format!(
                "SELECT d.coleccion, d.id, d.fuente, d.anio, d.titulo, d.revista, \
                 d.primer_autor, f.ubicacion, \
                 snippet(fragmento_fts, 0, '[', ']', '...', 32) AS snippet, \
                 round(bm25(fragmento_fts), 3) AS bm25_rank \
                 FROM fragmento_fts \
                 JOIN fragmento f ON f.rowid = fragmento_fts.rowid \
                 JOIN documento d ON d.ref = f.doc_ref \
                 WHERE fragmento_fts MATCH '{fts_expr}'{col_clause} \
                 ORDER BY bm25(fragmento_fts) LIMIT {limit};"
            );
            match run_sqlite_json_query(Path::new(idx), &sql) {
                Ok(rows) => {
                    for r in rows {
                        outcome.indice_hits.push(LiteratureHit {
                            source_db: "indice.sqlite".to_string(),
                            doc_id: json_str(&r, "id"),
                            title: json_str(&r, "titulo"),
                            year: json_i64(&r, "anio"),
                            journal: json_str(&r, "revista"),
                            collection_or_section: format!(
                                "{} · {}",
                                json_str(&r, "coleccion"),
                                json_str(&r, "ubicacion")
                            ),
                            doi: String::new(),
                            cohort_or_author: json_str(&r, "primer_autor"),
                            snippet: json_str(&r, "snippet"),
                            score_label: r
                                .get("bm25_rank")
                                .and_then(serde_json::Value::as_f64)
                                .map_or_else(String::new, |v| format!("BM25 {v:.2}")),
                        });
                    }
                }
                Err(e) => outcome.warnings.push(format!("indice_sqlite query: {e}")),
            }
        } else {
            outcome
                .warnings
                .push("No local fragment index (`indice_sqlite`) configured.".to_string());
        }
    }

    // 3. Direct read-only FTS5 query on `fichas_sqlite`
    if let Some(ref fic) = cfg.fichas_sqlite
        && Path::new(fic).is_file()
    {
        let sql = format!(
            "SELECT a.id, a.anio, a.titulo, a.revista, a.doi, a.diseno, a.cohorte, \
             b.seccion, snippet(busqueda, 2, '[', ']', '...', 32) AS snippet, \
             round(bm25(busqueda), 3) AS bm25_rank \
             FROM busqueda b \
             JOIN articulo a ON a.id = b.id \
             WHERE busqueda MATCH '{fts_expr}' \
             ORDER BY bm25(busqueda) LIMIT {limit};"
        );
        match run_sqlite_json_query(Path::new(fic), &sql) {
            Ok(rows) => {
                for r in rows {
                    let cohorte = json_str(&r, "cohorte");
                    let diseno = json_str(&r, "diseno");
                    let meta = if !cohorte.is_empty() && !diseno.is_empty() {
                        format!("{diseno} · {cohorte}")
                    } else if !cohorte.is_empty() {
                        cohorte
                    } else {
                        diseno
                    };
                    outcome.fichas_hits.push(LiteratureHit {
                        source_db: "_fichas.sqlite".to_string(),
                        doc_id: json_str(&r, "id"),
                        title: json_str(&r, "titulo"),
                        year: json_i64(&r, "anio"),
                        journal: json_str(&r, "revista"),
                        collection_or_section: json_str(&r, "seccion"),
                        doi: json_str(&r, "doi"),
                        cohort_or_author: meta,
                        snippet: json_str(&r, "snippet"),
                        score_label: r
                            .get("bm25_rank")
                            .and_then(serde_json::Value::as_f64)
                            .map_or_else(String::new, |v| format!("BM25 {v:.2}")),
                    });
                }
            }
            Err(e) => outcome.warnings.push(format!("fichas_sqlite query: {e}")),
        }
    } else {
        outcome
            .warnings
            .push("No structured literature cards DB (`fichas_sqlite`) configured.".to_string());
    }

    outcome
}

/// Render the live read-only **Local Semantic Literature Search** panel.
pub fn render_literature_search_panel(
    ui: &mut Ui,
    state: &mut LiteratureSearchState,
    accent: Color32,
) {
    state.poll();
    let colors = SemanticColors::for_mode(ThemeMode::from_dark(ui.visuals().dark_mode));

    section_card(ui, Some(accent), |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.strong("Local Semantic Literature Search (Read-Only)");
            badge(
                ui,
                if state.indice_present() {
                    "indice.sqlite OK"
                } else {
                    "indice.sqlite —"
                },
                if state.indice_present() {
                    colors.ok
                } else {
                    colors.muted
                },
            );
            badge(
                ui,
                if state.fichas_present() {
                    "_fichas.sqlite OK"
                } else {
                    "_fichas.sqlite —"
                },
                if state.fichas_present() {
                    colors.ok
                } else {
                    colors.muted
                },
            );
            if state.hybrid_cli_present() {
                badge(ui, "768d Hybrid CLI Ready", colors.info);
            }
            if ui.small_button("⟳ Config").clicked() {
                state.reload_config();
            }
        });

        if !state.has_configured_sources() {
            ui.label(
                RichText::new(format!(
                    "Configure local read-only SQLite indices in {} to search your full literature corpus directly from PathCraft.",
                    state.config_path.display()
                ))
                .small()
                .weak(),
            );
            return;
        }

        ui.add_space(4.0);
        let mut run_now = false;
        ui.horizontal_wrapped(|ui| {
            let resp = ui.add(
                egui::TextEdit::singleline(&mut state.query)
                    .desired_width(280.0)
                    .hint_text("Search targets, pathways, drugs, cohorts (e.g. Klotho STAT3)..."),
            );
            if resp.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter)) {
                run_now = true;
            }
            ui.label("Collection:");
            ui.add(
                egui::TextEdit::singleline(&mut state.collection_filter)
                    .desired_width(90.0)
                    .hint_text("all"),
            );
            if state.hybrid_cli_present() {
                ui.checkbox(&mut state.use_hybrid_cli, "Hybrid RRF");
            }
            if ui
                .add_enabled(!state.searching, egui::Button::new("Search Literature"))
                .clicked()
            {
                run_now = true;
            }
            if state.searching {
                ui.spinner();
            }
        });

        if run_now {
            state.trigger_search(ui.ctx());
        }

        if let Some(ref outcome) = state.last_outcome {
            ui.separator();
            ui.horizontal_wrapped(|ui| {
                ui.strong(format!("Results for \"{}\"", outcome.query));
                badge(ui, &outcome.engine, colors.info);
                badge(
                    ui,
                    &format!("{} index fragments", outcome.indice_hits.len()),
                    colors.ok,
                );
                badge(
                    ui,
                    &format!("{} structured cards", outcome.fichas_hits.len()),
                    accent,
                );
            });
            for w in &outcome.warnings {
                ui.label(RichText::new(format!("⚠ {w}")).small().color(colors.warn));
            }

            if !outcome.fichas_hits.is_empty() {
                ui.add_space(4.0);
                ui.strong("Structured Literature Cards (_fichas.sqlite)");
                for h in &outcome.fichas_hits {
                    ui.group(|ui| {
                        ui.horizontal_wrapped(|ui| {
                            ui.strong(format!(
                                "{} ({})",
                                if h.title.is_empty() { &h.doc_id } else { &h.title },
                                h.year.map_or_else(|| "n.d.".into(), |y| y.to_string())
                            ));
                            if !h.collection_or_section.is_empty() {
                                badge(ui, &h.collection_or_section, accent);
                            }
                            if !h.score_label.is_empty() {
                                badge(ui, &h.score_label, colors.muted);
                            }
                        });
                        if !h.journal.is_empty() || !h.cohort_or_author.is_empty() || !h.doi.is_empty() {
                            ui.label(
                                RichText::new(format!(
                                    "{} · {} · {}",
                                    h.journal, h.cohort_or_author, h.doi
                                ))
                                .small()
                                .weak(),
                            );
                        }
                        if !h.snippet.is_empty() {
                            ui.label(RichText::new(&h.snippet).small());
                        }
                    });
                }
            }

            if !outcome.indice_hits.is_empty() {
                ui.add_space(6.0);
                ui.strong("Full-Text / Semantic Index Fragments (indice.sqlite)");
                for h in &outcome.indice_hits {
                    ui.group(|ui| {
                        ui.horizontal_wrapped(|ui| {
                            ui.strong(format!(
                                "{} ({})",
                                if h.title.is_empty() { &h.doc_id } else { &h.title },
                                h.year.map_or_else(|| "n.d.".into(), |y| y.to_string())
                            ));
                            if !h.collection_or_section.is_empty() {
                                badge(ui, &h.collection_or_section, colors.info);
                            }
                            if !h.score_label.is_empty() {
                                badge(ui, &h.score_label, colors.muted);
                            }
                        });
                        if !h.journal.is_empty() || !h.cohort_or_author.is_empty() {
                            ui.label(
                                RichText::new(format!("{} · {}", h.cohort_or_author, h.journal))
                                    .small()
                                    .weak(),
                            );
                        }
                        if !h.snippet.is_empty() {
                            ui.label(RichText::new(&h.snippet).small());
                        }
                    });
                }
            }
        }
    });
}
