#![forbid(unsafe_code)]

//! `craftbio-ui` — Shared scientific UI layer for the CraftBio desktop suite, built directly on
//! upstream ArtCraft shared libraries (`craft-theme`, `craft-ui`, `craft-window`, `craft-dialogs`,
//! `craft-settings`, `craft-keymap`, `craft-i18n`).
//!
//! Provides:
//! - [`theme`]: unified dark/light scientific palettes derived from [`craft_theme`] OKLCH 12-step
//!   WCAG contrast-validated ramps with per-app brand accents and semantic status colors;
//! - [`prefs`]: persistent per-app UI preferences backed by [`craft_settings::SettingsStore`];
//! - [`window`]: consistent OS/Wayland/Hyprland/macOS/Windows frame policy via [`craft_window`];
//! - [`dialogs`]: non-blocking native file & folder pickers wired to [`egui::Context`] repaint;
//! - [`ribbon`]: dynamic `$CRAFT_DATA_DIR/registry.d/` Suite Ribbon + Layer 2 privacy indicator;
//! - [`kb_panels`]: reusable ArtCraft-aligned KB evidence, analog radar, PK calibration, docking
//!   selectivity, sequence target, 3D dossier, construct precedent, `BiologicalContext v2` editor,
//!   and Animal<->Human translational concordance views;
//! - [`chrome`]: reusable scientific status bars, badges, cards and key-value grids for `egui 0.37`.

pub mod chrome;
pub mod dialogs;
pub mod kb_panels;
pub mod literature;
pub mod prefs;
pub mod ribbon;
pub mod theme;
pub mod window;

pub use craft_dialogs;
pub use craft_i18n;
pub use craft_keymap;
pub use craft_settings;
pub use craft_theme;
pub use craft_ui;
pub use craft_window;
pub use egui;

pub use chrome::{badge, kv_grid, section_card, status_bar, theme_toggle_button};
pub use dialogs::{
    choose_folder, dialogs_for_egui, open_chemical_file, open_sequence_file, open_structure_file,
    save_file,
};
pub use kb_panels::{
    KbRuntimeCache, default_human_context, default_mouse_context,
    render_biological_context_editor, render_entity_evidence_stack, render_kb_admet_calibration,
    render_kb_analog_radar, render_kb_construct_precedents, render_kb_docking_brief,
    render_kb_sequence_brief, render_kb_structure_dossier, render_translational_concordance_panel,
};
pub use literature::{
    LiteratureHit, LiteratureSearchOutcome, LiteratureSearchState, LocalLiteratureConfig,
    load_literature_config_from, render_literature_search_panel, sanitize_fts5_terms,
};
pub use prefs::{CommonUiPrefs, open_settings, titlebar_pref};
pub use ribbon::{
    SuiteRibbonAction, SuiteRibbonState, SuiteToolEntry, launch_suite_tool,
    load_suite_tools_from_dir, render_suite_ribbon, render_suite_ribbon_with_actions,
};
pub use theme::{AppAccent, CraftBioTheme, SemanticColors, ThemeMode, rgba_to_color32};
pub use window::{WindowConfig, build_viewport};

#[cfg(test)]
mod tests {
    use super::*;
    use craft_dialogs::{Answer, Request, Wake};
    use craft_window::policy::{
        Backend, Desktop, DesktopKind, Frame, Os, Runtime, TitleBarPref, WindowKind, decide,
    };
    use std::path::PathBuf;

    #[test]
    fn theme_applies_dark_and_light_palettes_with_brand_accent() {
        let ctx = egui::Context::default();
        let dark = CraftBioTheme::new(ThemeMode::Dark, AppAccent::ADMET_EMERALD);
        let dark_tokens = dark.resolve_tokens();
        let dark_sem = SemanticColors::from_tokens(&dark_tokens);
        assert_ne!(dark_sem.ok, dark_sem.danger);

        dark.apply(&ctx);
        let dark_vis = ctx.global_style().visuals.clone();
        assert!(dark_vis.dark_mode);
        assert_eq!(
            dark_vis.selection.stroke.color,
            AppAccent::ADMET_EMERALD.color32()
        );

        let light = CraftBioTheme::new(ThemeMode::Light, AppAccent::BIOMOL_CYAN);
        light.apply(&ctx);
        let light_vis = ctx.global_style().visuals.clone();
        assert!(!light_vis.dark_mode);
        assert_eq!(
            light_vis.selection.stroke.color,
            AppAccent::BIOMOL_CYAN.color32()
        );
    }

    #[test]
    fn common_ui_prefs_defaults_and_serde_roundtrip() {
        let prefs = CommonUiPrefs::default();
        assert!(!prefs.dark_mode);
        assert!(!prefs.use_system_titlebar);
        assert_eq!(prefs.language, "es");
        assert!((prefs.font_scale - 1.0).abs() < f32::EPSILON);
        assert_eq!(
            titlebar_pref(prefs.use_system_titlebar),
            TitleBarPref::Integrated
        );
        assert_eq!(titlebar_pref(true), TitleBarPref::System);

        let json = serde_json::to_string(&prefs).unwrap_or_default();
        let parsed: CommonUiPrefs = serde_json::from_str(&json).unwrap_or_default();
        assert_eq!(parsed, prefs);
    }

    #[test]
    fn tiling_wayland_desktop_uses_native_frame_policy() {
        let tiling = Desktop {
            kind: DesktopKind::Tiling,
            ssd: Some(true),
            gtk_theme: None,
            icon_theme: None,
        };
        let decision = decide(
            Os::Linux,
            Runtime::Native,
            Backend::Wayland,
            &tiling,
            WindowKind::Main,
            TitleBarPref::Integrated,
            None,
        );
        assert_eq!(decision.frame, Frame::Native);
    }

    #[test]
    fn fts5_sanitizer_strips_injection_chars_safely() {
        assert_eq!(
            sanitize_fts5_terms("Klotho'; DROP TABLE documento; -- STAT3"),
            "\"Klotho\" OR \"DROP\" OR \"TABLE\" OR \"documento\" OR \"--\" OR \"STAT3\""
        );
        assert_eq!(sanitize_fts5_terms("   ';\"   "), "");
    }

    #[test]
    fn non_blocking_dialogs_roundtrip_with_override() {
        let mut dialogs = craft_dialogs::Dialogs::<&'static str>::new(Wake::none());
        dialogs.set_override(Some(Box::new(|req| match req {
            Request::File(_) => Answer::Paths(vec![PathBuf::from("molecules.smi")]),
            Request::Message(_) => Answer::Cancelled,
        })));
        dialogs.ask(open_chemical_file(None), "import");
        dialogs.show_pending::<wgpu_dummy::NoWindow>(None);
        let answers = dialogs.take_answers();
        assert_eq!(answers.len(), 1);
        assert_eq!(answers[0].0, "import");
        assert_eq!(
            answers[0].1,
            Answer::Paths(vec![PathBuf::from("molecules.smi")])
        );
    }

    #[test]
    fn suite_ribbon_loads_dynamic_registry_manifests_safely() {
        let dir = std::env::temp_dir().join(format!("craftbio_ui_ribbon_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let _ = std::fs::create_dir_all(&dir);
        let manifest = r#"{"tool_id":"pathcraft","display_name":"PathCraft","is_private":false}"#;
        let _ = std::fs::write(dir.join("pathcraft.json"), manifest);
        let tools = load_suite_tools_from_dir(&dir);
        assert_eq!(tools.len(), 1);
        assert_eq!(tools[0].tool_id, "pathcraft");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn default_biological_context_presets_validate_cleanly() {
        let human = default_human_context();
        let mouse = default_mouse_context();
        assert!(human.validate().iter().all(|i| i.severity != craftbio_kb::ValidationSeverity::Error));
        assert!(mouse.validate().iter().all(|i| i.severity != craftbio_kb::ValidationSeverity::Error));
    }

    mod wgpu_dummy {
        use raw_window_handle::{
            DisplayHandle, HandleError, HasDisplayHandle, HasWindowHandle, WindowHandle,
        };

        pub struct NoWindow;

        impl HasWindowHandle for NoWindow {
            fn window_handle(&self) -> Result<WindowHandle<'_>, HandleError> {
                Err(HandleError::Unavailable)
            }
        }

        impl HasDisplayHandle for NoWindow {
            fn display_handle(&self) -> Result<DisplayHandle<'_>, HandleError> {
                Err(HandleError::Unavailable)
            }
        }
    }
}
