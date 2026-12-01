//! Dynamic CraftBio **Suite Ribbon** & Active KB Context Strip (`egui 0.37`).
//!
//! Reads `$CRAFT_DATA_DIR/registry.d/*.json`, `$CRAFT_DATA_DIR/daemon/session.json`, and
//! `$CRAFT_DATA_DIR/knowledge/overlays/*.kbpack.zip` dynamically via `craftbio-sandbox` so public
//! desktop apps never hardcode private sibling repository names while still presenting a unified
//! live suite bar at runtime.

use std::path::{Path, PathBuf};
use std::process::Command;

use craftbio_kb::{
    SharedSuiteContext, default_suite_registry_dir, load_active_suite_context,
    mount_default_kb_overlays,
};
use craftbio_sandbox::{DEFAULT_MAX_FILE_BYTES, PathSandbox};
use egui::{Color32, RichText, Ui};
use serde::{Deserialize, Serialize};

use crate::chrome::badge;

/// Lightweight view of one drop-in tool manifest in `$CRAFT_DATA_DIR/registry.d/*.json`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SuiteToolEntry {
    pub tool_id: String,
    pub display_name: String,
    #[serde(default)]
    pub is_private: bool,
}

/// Snapshot of runtime CraftBio suite discovery, shared campaign context, and KB overlay status.
#[derive(Debug, Clone, Default)]
pub struct SuiteRibbonState {
    pub registered_tools: Vec<SuiteToolEntry>,
    pub shared_context: Option<SharedSuiteContext>,
    pub mounted_overlay_packs: usize,
    pub mounted_studies: usize,
    pub has_private_kb_overlay: bool,
}

/// Output of rendering the CraftBio Suite Ribbon for one frame.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SuiteRibbonAction {
    /// Set when the user clicked a sibling tool chip.
    pub clicked_tool: Option<String>,
    /// Set when the user clicked the live refresh icon (`⟳`).
    pub refresh_requested: bool,
}

impl SuiteRibbonState {
    /// Discover registered tools from `$CRAFT_DATA_DIR/registry.d/`, active campaign context from
    /// `$CRAFT_DATA_DIR/daemon/session.json`, and mounted KB overlays from `$CRAFT_DATA_DIR/knowledge/overlays/`.
    #[must_use]
    pub fn discover_local() -> Self {
        let mut state = Self::default();
        state.refresh();
        state
    }

    /// Reload registry manifests, shared suite session context, and mounted KB overlay counts.
    pub fn refresh(&mut self) {
        self.registered_tools = load_suite_tools_from_dir(&default_suite_registry_dir());
        self.shared_context = load_active_suite_context();
        if let Ok((kb, _)) = mount_default_kb_overlays() {
            self.mounted_overlay_packs = kb.manifests().len();
            self.mounted_studies = kb.study_count();
            self.has_private_kb_overlay = kb.has_private_overlay();
        } else {
            self.mounted_overlay_packs = 0;
            self.mounted_studies = 0;
            self.has_private_kb_overlay = false;
        }
    }

    /// Concise English summary of the active `BiologicalContext v2` (if any).
    #[must_use]
    pub fn active_context_banner(&self) -> Option<String> {
        self.shared_context
            .as_ref()
            .and_then(|s| s.active_context.as_ref())
            .map(|c| c.figure_metadata_banner())
    }
}

/// Sanitize and spawn an installed sibling desktop GUI binary for `tool_id` without shell
/// interpolation (checks `$HOME/.local/bin/<tool_id>` first, then `$PATH`).
pub fn launch_suite_tool(tool_id: &str) -> Result<String, String> {
    let clean: String = tool_id
        .trim()
        .chars()
        .filter(|c| c.is_ascii_alphanumeric() || matches!(c, '-' | '_'))
        .take(32)
        .collect();
    if clean.is_empty() {
        return Err("empty suite tool identifier".to_string());
    }
    let bin = resolve_suite_gui_binary(&clean)
        .ok_or_else(|| format!("desktop binary '{clean}' not found in ~/.local/bin or PATH"))?;
    Command::new(&bin)
        .spawn()
        .map_err(|e| format!("failed to launch '{}': {e}", bin.display()))?;
    Ok(format!("Launched {clean}"))
}

fn resolve_suite_gui_binary(clean_tool_id: &str) -> Option<PathBuf> {
    if let Ok(home) = std::env::var("HOME") {
        let candidate = PathBuf::from(home)
            .join(".local")
            .join("bin")
            .join(clean_tool_id);
        if candidate.is_file() {
            return Some(candidate);
        }
    }
    if let Ok(path_env) = std::env::var("PATH") {
        for dir in std::env::split_paths(&path_env) {
            let candidate = dir.join(clean_tool_id);
            if candidate.is_file() {
                return Some(candidate);
            }
        }
    }
    None
}

/// Render a compact horizontal CraftBio **Suite Ribbon** showing dynamically discovered tools,
/// active `BiologicalContext v2` banner, mounted KB study count, and Layer 2 privacy indicator.
/// Returns `Some(tool_id)` if the user clicks a sibling tool chip (for Craft Link / launch routing).
pub fn render_suite_ribbon(
    ui: &mut Ui,
    active_tool_id: &str,
    state: &SuiteRibbonState,
) -> Option<String> {
    render_suite_ribbon_with_actions(ui, active_tool_id, state).clicked_tool
}

/// Extended variant of [`render_suite_ribbon`] that also exposes a manual live-refresh button.
pub fn render_suite_ribbon_with_actions(
    ui: &mut Ui,
    active_tool_id: &str,
    state: &SuiteRibbonState,
) -> SuiteRibbonAction {
    let mut action = SuiteRibbonAction::default();
    ui.horizontal_wrapped(|ui| {
        ui.label(RichText::new("CraftBio Suite").small().strong());
        ui.separator();

        if state.registered_tools.is_empty() {
            badge(ui, active_tool_id, Color32::from_rgb(37, 99, 235));
        } else {
            for tool in &state.registered_tools {
                let is_active = tool.tool_id.eq_ignore_ascii_case(active_tool_id);
                let label = if is_active {
                    format!("● {}", tool.tool_id)
                } else {
                    tool.tool_id.clone()
                };
                if is_active {
                    badge(ui, &label, Color32::from_rgb(37, 99, 235));
                } else if ui
                    .small_button(&label)
                    .on_hover_text(&tool.display_name)
                    .clicked()
                {
                    action.clicked_tool = Some(tool.tool_id.clone());
                }
            }
        }

        ui.separator();

        let kb_label = format!(
            "KB: {} pack(s) · {} studies",
            state.mounted_overlay_packs, state.mounted_studies
        );
        let kb_col = if state.mounted_studies > 0 {
            Color32::from_rgb(5, 150, 105)
        } else {
            Color32::from_rgb(100, 116, 139)
        };
        badge(ui, &kb_label, kb_col);

        if state.has_private_kb_overlay {
            badge(ui, "L2 LOCAL ONLY", Color32::from_rgb(217, 119, 6));
        }

        if ui
            .small_button("⟳")
            .on_hover_text("Reload CraftBio suite registry, session context, and KB overlays")
            .clicked()
        {
            action.refresh_requested = true;
        }

        if let Some(banner) = state.active_context_banner() {
            let short: String = if banner.chars().count() > 64 {
                format!("{}…", banner.chars().take(63).collect::<String>())
            } else {
                banner.clone()
            };
            ui.label(RichText::new(short).small().weak())
                .on_hover_text(banner);
        } else if let Some(ref sc) = state.shared_context
            && !sc.campaign_id.is_empty()
        {
            ui.label(
                RichText::new(format!("Campaign: {}", sc.campaign_id))
                    .small()
                    .weak(),
            );
        }
    });
    action
}

/// Helper to load `SuiteRibbonState` from an explicit registry path (used in tests).
#[must_use]
pub fn load_suite_tools_from_dir(reg_dir: &Path) -> Vec<SuiteToolEntry> {
    let mut out = Vec::new();
    if let Ok(sb) = PathSandbox::new(Some(reg_dir.to_path_buf()), None, DEFAULT_MAX_FILE_BYTES)
        && let Ok(rd) = std::fs::read_dir(reg_dir)
    {
        let mut entries: Vec<std::path::PathBuf> = rd
            .filter_map(Result::ok)
            .map(|e| e.path())
            .filter(|p| {
                p.extension()
                    .and_then(|e| e.to_str())
                    .is_some_and(|e| e.eq_ignore_ascii_case("json"))
            })
            .collect();
        entries.sort();
        for p in entries {
            if let Ok(raw) = sb.read_string(&p)
                && let Ok(entry) = serde_json::from_str::<SuiteToolEntry>(&raw)
            {
                out.push(entry);
            }
        }
    }
    out
}
