//! Cohesive dark/light scientific themes built on upstream ArtCraft [`craft_theme`]
//! (OKLCH 12-step WCAG contrast-validated ramps derived from per-app brand accents).

use craft_theme::{
    Appearance, Contrast, Mode, Rgba, Size, SUITE_DEFAULT, TextSize, ThemeDef, Tokens, builtins,
    resolve,
};
use egui::{Color32, CornerRadius, Stroke, Visuals};
use serde::{Deserialize, Serialize};

/// Convert an upstream [`craft_theme::Rgba`] token color into [`egui::Color32`].
#[must_use]
pub fn rgba_to_color32(c: Rgba) -> Color32 {
    let [r, g, b, a] = c.0;
    Color32::from_rgba_unmultiplied(r, g, b, a)
}

/// Light or dark theme mode shared across CraftBio apps.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum ThemeMode {
    #[default]
    Light,
    Dark,
}

impl ThemeMode {
    #[must_use]
    pub const fn from_dark(dark: bool) -> Self {
        if dark { Self::Dark } else { Self::Light }
    }

    #[must_use]
    pub const fn is_dark(self) -> bool {
        matches!(self, Self::Dark)
    }

    #[must_use]
    pub const fn to_craft_mode(self) -> Mode {
        match self {
            Self::Dark => Mode::Dark,
            Self::Light => Mode::Light,
        }
    }

    pub fn toggle(&mut self) {
        *self = match self {
            Self::Dark => Self::Light,
            Self::Light => Self::Dark,
        };
    }

    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::Dark => "Dark",
            Self::Light => "Light",
        }
    }

    /// Label for a button that switches to the opposite mode.
    #[must_use]
    pub const fn switch_label(self) -> &'static str {
        match self {
            Self::Dark => "Light",
            Self::Light => "Dark",
        }
    }
}

/// Brand accent color for a CraftBio application.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AppAccent {
    pub r: u8,
    pub g: u8,
    pub b: u8,
}

impl AppAccent {
    pub const ADMET_EMERALD: Self = Self::rgb(16, 185, 129);
    pub const BIOMOL_CYAN: Self = Self::rgb(14, 165, 233);
    pub const CHEM_AMBER: Self = Self::rgb(245, 158, 11);
    pub const DOCK_VIOLET: Self = Self::rgb(139, 92, 246);
    pub const PATH_CORAL: Self = Self::rgb(239, 68, 68);
    pub const SEQ_INDIGO: Self = Self::rgb(99, 102, 241);
    pub const GENE_TEAL: Self = Self::rgb(20, 184, 166);

    #[must_use]
    pub const fn rgb(r: u8, g: u8, b: u8) -> Self {
        Self { r, g, b }
    }

    #[must_use]
    pub const fn color32(self) -> Color32 {
        Color32::from_rgb(self.r, self.g, self.b)
    }

    #[must_use]
    pub const fn rgba(self) -> Rgba {
        Rgba::rgb(self.r, self.g, self.b)
    }

    #[must_use]
    pub fn soft_fill(self, dark: bool) -> Color32 {
        Color32::from_rgba_unmultiplied(self.r, self.g, self.b, if dark { 56 } else { 36 })
    }
}

/// Semantic scientific status colors calibrated for contrast on light and dark backgrounds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SemanticColors {
    pub ok: Color32,
    pub warn: Color32,
    pub danger: Color32,
    pub info: Color32,
    pub muted: Color32,
    pub card_stroke: Color32,
}

impl SemanticColors {
    #[must_use]
    pub const fn for_mode(mode: ThemeMode) -> Self {
        match mode {
            ThemeMode::Dark => Self {
                ok: Color32::from_rgb(52, 211, 153),
                warn: Color32::from_rgb(251, 191, 36),
                danger: Color32::from_rgb(248, 113, 113),
                info: Color32::from_rgb(56, 189, 248),
                muted: Color32::from_rgb(148, 163, 184),
                card_stroke: Color32::from_rgb(51, 65, 85),
            },
            ThemeMode::Light => Self {
                ok: Color32::from_rgb(5, 150, 105),
                warn: Color32::from_rgb(217, 119, 6),
                danger: Color32::from_rgb(220, 38, 38),
                info: Color32::from_rgb(2, 132, 199),
                muted: Color32::from_rgb(100, 116, 139),
                card_stroke: Color32::from_rgb(203, 213, 225),
            },
        }
    }

    /// Derive WCAG contrast-verified semantic status colors directly from resolved [`craft_theme::Tokens`].
    #[must_use]
    pub fn from_tokens(tokens: &Tokens) -> Self {
        Self {
            ok: rgba_to_color32(tokens.color.status.good.fg),
            warn: rgba_to_color32(tokens.color.status.warn.fg),
            danger: rgba_to_color32(tokens.color.status.bad.fg),
            info: rgba_to_color32(tokens.color.status.info.fg),
            muted: rgba_to_color32(tokens.color.text.muted),
            card_stroke: rgba_to_color32(tokens.color.line.border),
        }
    }
}

/// Complete CraftBio desktop theme specification backed by ArtCraft [`craft_theme`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CraftBioTheme {
    pub mode: ThemeMode,
    pub accent: AppAccent,
    pub corner_radius: u8,
}

impl CraftBioTheme {
    #[must_use]
    pub const fn new(mode: ThemeMode, accent: AppAccent) -> Self {
        Self {
            mode,
            accent,
            corner_radius: 6,
        }
    }

    /// Resolve full WCAG contrast-checked ArtCraft [`craft_theme::Tokens`] from the built-in
    /// ArtCraft suite theme overridden with this application's brand accent seed.
    #[must_use]
    pub fn resolve_tokens(self) -> Tokens {
        let base_theme: &ThemeDef = builtins()
            .iter()
            .find(|t| t.id.as_str() == SUITE_DEFAULT)
            .or_else(|| builtins().first())
            .map_or_else(|| &builtins()[0], |t| t);
        let themed = base_theme.with_accent(self.accent.rgba());
        let appearance = Appearance {
            mode: self.mode.to_craft_mode(),
            contrast: Contrast::Standard,
            size: Size::Compact,
            text_size: TextSize::Small,
            reduced_motion: false,
        };
        resolve(&themed, appearance, None).tokens
    }

    /// Build `egui::Visuals` derived from ArtCraft [`craft_theme::Tokens`] for consistent controls
    /// and WCAG-validated contrast across Light and Dark modes.
    #[must_use]
    pub fn visuals(self) -> Visuals {
        let dark = self.mode.is_dark();
        let tokens = self.resolve_tokens();
        let mut visuals = if dark {
            Visuals::dark()
        } else {
            Visuals::light()
        };

        let fg_color = rgba_to_color32(tokens.color.text.normal);
        let muted_color = rgba_to_color32(tokens.color.text.muted);
        let panel_fill = rgba_to_color32(tokens.color.surface.panel);
        let window_fill = rgba_to_color32(tokens.color.surface.raised);
        let extreme_fill = rgba_to_color32(tokens.color.surface.sunken);
        let border_color = rgba_to_color32(tokens.color.line.border);
        let control_fill = rgba_to_color32(tokens.color.surface.control);
        let hover_fill = rgba_to_color32(tokens.color.state.hover);
        let active_fill = rgba_to_color32(tokens.color.state.pressed);
        let open_fill = rgba_to_color32(tokens.color.state.selected);
        let radius = CornerRadius::same(self.corner_radius);
        let fg_stroke = Stroke::new(1.0, fg_color);

        visuals.widgets.noninteractive.bg_fill = panel_fill;
        visuals.widgets.noninteractive.weak_bg_fill = panel_fill;
        visuals.widgets.noninteractive.fg_stroke = fg_stroke;
        visuals.widgets.noninteractive.bg_stroke = Stroke::new(1.0, border_color);
        visuals.widgets.noninteractive.corner_radius = radius;

        visuals.widgets.inactive.bg_fill = control_fill;
        visuals.widgets.inactive.weak_bg_fill = control_fill;
        visuals.widgets.inactive.fg_stroke = fg_stroke;
        visuals.widgets.inactive.bg_stroke = Stroke::new(1.0, border_color);
        visuals.widgets.inactive.corner_radius = radius;

        visuals.widgets.hovered.bg_fill = hover_fill;
        visuals.widgets.hovered.weak_bg_fill = hover_fill;
        visuals.widgets.hovered.fg_stroke = fg_stroke;
        visuals.widgets.hovered.bg_stroke = Stroke::new(1.0, self.accent.color32());
        visuals.widgets.hovered.corner_radius = radius;

        visuals.widgets.active.bg_fill = active_fill;
        visuals.widgets.active.weak_bg_fill = active_fill;
        visuals.widgets.active.fg_stroke = fg_stroke;
        visuals.widgets.active.bg_stroke = Stroke::new(1.2, self.accent.color32());
        visuals.widgets.active.corner_radius = radius;

        visuals.widgets.open.bg_fill = open_fill;
        visuals.widgets.open.weak_bg_fill = open_fill;
        visuals.widgets.open.fg_stroke = fg_stroke;
        visuals.widgets.open.bg_stroke = Stroke::new(1.0, self.accent.color32());
        visuals.widgets.open.corner_radius = radius;

        visuals.panel_fill = panel_fill;
        visuals.window_fill = window_fill;
        visuals.extreme_bg_color = extreme_fill;
        visuals.faint_bg_color = rgba_to_color32(tokens.color.state.stripe);
        visuals.weak_text_color = Some(muted_color);
        visuals.window_stroke = Stroke::new(1.0, border_color);
        visuals.window_corner_radius = CornerRadius::same(self.corner_radius.saturating_add(2));
        visuals.selection.bg_fill = self.accent.soft_fill(dark);
        visuals.selection.stroke = Stroke::new(1.2, self.accent.color32());
        visuals.hyperlink_color = rgba_to_color32(tokens.color.accent.text);
        visuals.warn_fg_color = rgba_to_color32(tokens.color.status.warn.fg);
        visuals.error_fg_color = rgba_to_color32(tokens.color.status.bad.fg);
        visuals
    }

    /// Apply this theme to an `egui::Context`.
    pub fn apply(self, ctx: &egui::Context) {
        ctx.set_visuals(self.visuals());
    }
}
