#![forbid(unsafe_code)]

//! Canonical CLI promoter for the CraftBio KB read-only content-addressed store (`DEC-2201f47c`).
//!
//! Intended to be invoked **exclusively by `fw`** after interactive confirmation by SM:
//! - `craftbio-kb-promote promote --kbpack <staged.zip> [--sqlite <staged.sqlite>] (--store-dir <dir> | $CRAFT_DATA_DIR) (--staged-manifest <m.json> | --capsule <cap> --run-id <run> --result-sha256 <sha64> [--status <validado_no_publicado|publicado>]) [--approved-by SM]`
//! - `craftbio-kb-promote verify [--store-dir <dir>] [--hash <16hex>]` (the canonical verifier)
//! - `craftbio-kb-promote list [--store-dir <dir>]`
//! - `craftbio-kb-promote backfill-manifest --kbpack <legacy.zip> [--sqlite <legacy.sqlite>] --capsule <cap> --run-id <run> --result-sha256 <sha64> --status <validado_no_publicado|publicado> [--approved-by SM] [--dry-run] [--force]`
//!
//! `--approved-by` is **declarative**: any process able to run this binary can claim `SM`. The real
//! approval control is `fw` (hook that blocks this binary outside `fw` plus the registry of SM's
//! interactive confirmation). The store location must be explicit (`--store-dir` or `CRAFT_DATA_DIR`).

use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;
use std::process::ExitCode;

use craftbio_kb::{
    PromotionProvenance, PublicationStatus, backfill_overlay_manifest, list_overlay_store,
    promote_staged_overlay_to_store, provenance_from_staged_manifest, utc_now_iso8601,
    verify_overlay_store,
};

/// Strictly parsed flags: unknown flags, missing values, values that look like flags (`--x`),
/// duplicates and positional arguments are errors (N10).
struct Flags {
    values: BTreeMap<String, String>,
    bools: BTreeSet<String>,
}

impl Flags {
    fn parse(args: &[String], value_flags: &[&str], bool_flags: &[&str]) -> Result<Self, String> {
        let mut values = BTreeMap::new();
        let mut bools = BTreeSet::new();
        let mut i = 0usize;
        while i < args.len() {
            let a = args[i].as_str();
            if bool_flags.contains(&a) {
                if !bools.insert(a.to_string()) {
                    return Err(format!("duplicate flag {a}"));
                }
                i += 1;
            } else if value_flags.contains(&a) {
                let Some(v) = args.get(i + 1) else {
                    return Err(format!("flag {a} requires a value"));
                };
                if v.starts_with("--") {
                    return Err(format!("flag {a} requires a value, got another flag '{v}'"));
                }
                if values.insert(a.to_string(), v.clone()).is_some() {
                    return Err(format!("duplicate flag {a}"));
                }
                i += 2;
            } else if a.starts_with("--") {
                return Err(format!("unknown flag {a}"));
            } else {
                return Err(format!("unexpected argument '{a}'"));
            }
        }
        Ok(Self { values, bools })
    }

    fn get(&self, flag: &str) -> Option<&str> {
        self.values.get(flag).map(String::as_str)
    }

    fn has(&self, flag: &str) -> bool {
        self.bools.contains(flag)
    }

    fn require(&self, flag: &str) -> Result<String, String> {
        self.get(flag)
            .filter(|s| !s.trim().is_empty())
            .map(str::to_string)
            .ok_or_else(|| format!("missing required argument {flag}"))
    }
}

/// N17: the store must be explicit; never fall back to `$XDG_DATA_HOME` / `$HOME`.
fn resolve_store_dir(flags: &Flags, craft_data_dir_env: Option<String>) -> Result<PathBuf, String> {
    if let Some(d) = flags.get("--store-dir").filter(|s| !s.trim().is_empty()) {
        return Ok(PathBuf::from(d));
    }
    match craft_data_dir_env.filter(|s| !s.trim().is_empty()) {
        Some(d) => Ok(PathBuf::from(d)
            .join("knowledge")
            .join("store")
            .join("overlays")),
        None => Err("no store location: pass --store-dir or set CRAFT_DATA_DIR".to_string()),
    }
}

fn store_dir(flags: &Flags) -> Result<PathBuf, String> {
    resolve_store_dir(flags, std::env::var("CRAFT_DATA_DIR").ok())
}

fn build_provenance(flags: &Flags) -> Result<PromotionProvenance, String> {
    let status_raw = flags
        .get("--status")
        .unwrap_or("validado_no_publicado")
        .to_string();
    let publication_status =
        PublicationStatus::parse_str(&status_raw).map_err(|e| e.to_string())?;
    let approved_by = flags
        .get("--approved-by")
        .filter(|s| !s.trim().is_empty())
        .map(str::to_string);
    let prov = PromotionProvenance {
        source_capsule: flags.require("--capsule")?,
        run_id: flags.require("--run-id")?,
        result_sha256: flags.require("--result-sha256")?,
        promoted_utc: utc_now_iso8601(),
        publication_status,
        approved_by,
    };
    prov.validate_complete().map_err(|e| e.to_string())?;
    Ok(prov)
}

fn print_json<T: serde::Serialize>(val: &T) -> ExitCode {
    match serde_json::to_string_pretty(val) {
        Ok(s) => {
            println!("{s}");
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("json serialization error: {e}");
            ExitCode::from(1)
        }
    }
}

fn print_usage() {
    println!(
        "craftbio-kb-promote — Canonical promoter for CraftBio KB read-only overlay store (DEC-2201f47c)\n\
         \n\
         Subcommands (intended for invocation by `fw` after interactive SM confirmation):\n\
           promote --kbpack <staged.kbpack.zip> [--sqlite <staged.sqlite>] [--store-dir <dir>]\n\
                   (--staged-manifest <staged.MANIFEST.json>\n\
                    | --capsule <capsule> --run-id <run_id> --result-sha256 <64hex>\n\
                      [--status <validado_no_publicado|publicado>])\n\
                   [--approved-by <name>]\n\
           verify  [--store-dir <dir>] [--hash <16hex>]     (canonical verifier; exit 1 if not all_ok)\n\
           list    [--store-dir <dir>]\n\
           backfill-manifest --kbpack <legacy.kbpack.zip> [--sqlite <legacy.sqlite>]\n\
                   --capsule <capsule> --run-id <run_id> --result-sha256 <64hex>\n\
                   [--status <validado_no_publicado|publicado>] [--approved-by <name>]\n\
                   [--dry-run] [--force]\n\
         \n\
         Store location: --store-dir, or $CRAFT_DATA_DIR/knowledge/store/overlays. One of them is\n\
         REQUIRED (no fallback to $XDG_DATA_HOME/$HOME).\n\
         \n\
         --staged-manifest: the curator's manifest is verified against the staged files and provides\n\
         the provenance; it cannot be combined with --capsule/--run-id/--result-sha256/--status.\n\
         \n\
         NOTE: --approved-by is DECLARATIVE. Any process able to run this binary can claim 'SM'.\n\
         The real approval control is fw (hook blocking this binary outside fw + registry of SM's\n\
         interactive confirmation); this tool only records what it is told.\n\
         \n\
         Re-promoting identical content with different provenance appends a 're_promotion' event\n\
         to overlays_history.jsonl (exit 0 only if recorded). A slot without history line is repaired\n\
         by promoting the same content again. A corrupt slot must be quarantined by hand\n\
         (mv <store>/<hash> <store>/.quarantine-<hash>-<utc>) and promoted again; it is never deleted."
    );
}

fn usage_err(e: &str) -> ExitCode {
    eprintln!("error: {e}");
    ExitCode::from(2)
}

fn run_promote(rest: &[String]) -> ExitCode {
    let flags = match Flags::parse(
        rest,
        &[
            "--kbpack",
            "--sqlite",
            "--store-dir",
            "--staged-manifest",
            "--capsule",
            "--run-id",
            "--result-sha256",
            "--status",
            "--approved-by",
        ],
        &[],
    ) {
        Ok(f) => f,
        Err(e) => return usage_err(&e),
    };
    let kbpack = match flags.require("--kbpack") {
        Ok(v) => PathBuf::from(v),
        Err(e) => return usage_err(&e),
    };
    let sqlite = flags.get("--sqlite").map(PathBuf::from);
    let store = match store_dir(&flags) {
        Ok(d) => d,
        Err(e) => return usage_err(&e),
    };
    let prov = if let Some(m) = flags.get("--staged-manifest") {
        for conflicting in ["--capsule", "--run-id", "--result-sha256", "--status"] {
            if flags.get(conflicting).is_some() {
                return usage_err(&format!(
                    "{conflicting} cannot be combined with --staged-manifest (provenance comes from the manifest)"
                ));
            }
        }
        let approved = flags
            .get("--approved-by")
            .filter(|s| !s.trim().is_empty())
            .map(str::to_string);
        match provenance_from_staged_manifest(
            &PathBuf::from(m),
            &kbpack,
            sqlite.as_deref(),
            approved,
        ) {
            Ok(p) => p,
            Err(e) => {
                eprintln!("staged manifest rejected: {e}");
                return ExitCode::from(1);
            }
        }
    } else {
        match build_provenance(&flags) {
            Ok(p) => p,
            Err(e) => return usage_err(&e),
        }
    };
    match promote_staged_overlay_to_store(&kbpack, sqlite.as_deref(), &store, prov) {
        Ok(res) => print_json(&res),
        Err(e) => {
            eprintln!("promote failed: {e}");
            ExitCode::from(1)
        }
    }
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().collect();
    let Some(cmd) = args.get(1).map(String::as_str) else {
        print_usage();
        return ExitCode::from(2);
    };
    if matches!(cmd, "--help" | "-h" | "help") {
        print_usage();
        return ExitCode::SUCCESS;
    }
    let rest = &args[2..];

    match cmd {
        "promote" => run_promote(rest),
        "verify" => {
            let flags = match Flags::parse(rest, &["--store-dir", "--hash"], &[]) {
                Ok(f) => f,
                Err(e) => return usage_err(&e),
            };
            let store = match store_dir(&flags) {
                Ok(d) => d,
                Err(e) => return usage_err(&e),
            };
            match verify_overlay_store(&store, flags.get("--hash")) {
                Ok(rep) => {
                    let ok = rep.all_ok;
                    let code = print_json(&rep);
                    if ok { code } else { ExitCode::from(1) }
                }
                Err(e) => {
                    eprintln!("verify failed: {e}");
                    ExitCode::from(1)
                }
            }
        }
        "list" => {
            let flags = match Flags::parse(rest, &["--store-dir"], &[]) {
                Ok(f) => f,
                Err(e) => return usage_err(&e),
            };
            let store = match store_dir(&flags) {
                Ok(d) => d,
                Err(e) => return usage_err(&e),
            };
            match list_overlay_store(&store) {
                Ok(rep) => print_json(&rep),
                Err(e) => {
                    eprintln!("list failed: {e}");
                    ExitCode::from(1)
                }
            }
        }
        "backfill-manifest" => {
            let flags = match Flags::parse(
                rest,
                &[
                    "--kbpack",
                    "--sqlite",
                    "--capsule",
                    "--run-id",
                    "--result-sha256",
                    "--status",
                    "--approved-by",
                ],
                &["--dry-run", "--force"],
            ) {
                Ok(f) => f,
                Err(e) => return usage_err(&e),
            };
            let kbpack = match flags.require("--kbpack") {
                Ok(v) => PathBuf::from(v),
                Err(e) => return usage_err(&e),
            };
            let sqlite = flags.get("--sqlite").map(PathBuf::from);
            let prov = match build_provenance(&flags) {
                Ok(p) => p,
                Err(e) => return usage_err(&e),
            };
            match backfill_overlay_manifest(
                &kbpack,
                sqlite.as_deref(),
                prov,
                flags.has("--dry-run"),
                flags.has("--force"),
            ) {
                Ok(rep) => print_json(&rep),
                Err(e) => {
                    eprintln!("backfill-manifest failed: {e}");
                    ExitCode::from(1)
                }
            }
        }
        other => {
            eprintln!(
                "unknown subcommand '{other}' (expected: promote, verify, list, backfill-manifest)"
            );
            ExitCode::from(2)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(items: &[&str]) -> Vec<String> {
        items.iter().map(|s| (*s).to_string()).collect()
    }

    #[test]
    fn n10_flag_value_starting_with_dashes_is_rejected() {
        let r = Flags::parse(
            &v(&["--capsule", "--run-id", "x"]),
            &["--capsule", "--run-id"],
            &[],
        );
        assert!(r.is_err());
    }

    #[test]
    fn n10_missing_value_unknown_duplicate_and_positional_are_rejected() {
        let vf = ["--capsule"];
        assert!(Flags::parse(&v(&["--capsule"]), &vf, &[]).is_err());
        assert!(Flags::parse(&v(&["--nope", "1"]), &vf, &[]).is_err());
        assert!(Flags::parse(&v(&["--capsule", "a", "--capsule", "b"]), &vf, &[]).is_err());
        assert!(Flags::parse(&v(&["stray"]), &vf, &[]).is_err());
        let ok = Flags::parse(&v(&["--capsule", "a", "--force"]), &vf, &["--force"]);
        assert!(ok.is_ok_and(|f| f.get("--capsule") == Some("a") && f.has("--force")));
    }

    #[test]
    fn n17_store_dir_requires_flag_or_craft_data_dir() {
        let Ok(none) = Flags::parse(&[], &["--store-dir"], &[]) else {
            return;
        };
        assert!(resolve_store_dir(&none, None).is_err());
        assert!(resolve_store_dir(&none, Some("  ".to_string())).is_err());
        let r = resolve_store_dir(&none, Some("/x/data".to_string()));
        assert_eq!(
            r.ok(),
            Some(PathBuf::from("/x/data/knowledge/store/overlays"))
        );
        let Ok(with) = Flags::parse(&v(&["--store-dir", "/y"]), &["--store-dir"], &[]) else {
            return;
        };
        assert_eq!(
            resolve_store_dir(&with, None).ok(),
            Some(PathBuf::from("/y"))
        );
    }
}
