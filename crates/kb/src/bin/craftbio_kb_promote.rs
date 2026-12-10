#![forbid(unsafe_code)]

//! Canonical CLI promoter for the CraftBio KB read-only content-addressed store (`DEC-2201f47c`).
//!
//! Intended to be invoked **exclusively by `fw`** after interactive confirmation by SM:
//! - `craftbio-kb-promote promote --kbpack <staged.zip> [--sqlite <staged.sqlite>] --store-dir <dir> --capsule <cap> --run-id <run> --result-sha256 <sha64> --status <validado_no_publicado|publicado> [--approved-by SM]`
//! - `craftbio-kb-promote verify [--store-dir <dir>] [--hash <16hex>]`
//! - `craftbio-kb-promote list [--store-dir <dir>]`
//! - `craftbio-kb-promote backfill-manifest --kbpack <legacy.zip> [--sqlite <legacy.sqlite>] --capsule <cap> --run-id <run> --result-sha256 <sha64> --status <validado_no_publicado|publicado> [--approved-by SM] [--dry-run] [--force]`

use std::path::PathBuf;
use std::process::ExitCode;

use craftbio_kb::{
    PromotionProvenance, PublicationStatus, backfill_overlay_manifest,
    default_kb_overlay_store_dir, list_overlay_store, promote_staged_overlay_to_store,
    utc_now_iso8601, verify_overlay_store,
};

fn flag_val(args: &[String], flag: &str) -> Option<String> {
    let mut i = 0usize;
    while i < args.len() {
        if args[i] == flag {
            return args.get(i + 1).cloned();
        }
        i += 1;
    }
    None
}

fn has_flag(args: &[String], flag: &str) -> bool {
    args.iter().any(|a| a == flag)
}

fn require_flag(args: &[String], flag: &str) -> Result<String, String> {
    flag_val(args, flag)
        .filter(|s| !s.trim().is_empty())
        .ok_or_else(|| format!("missing required argument {flag}"))
}

fn build_provenance(args: &[String]) -> Result<PromotionProvenance, String> {
    let source_capsule = require_flag(args, "--capsule")?;
    let run_id = require_flag(args, "--run-id")?;
    let result_sha256 = require_flag(args, "--result-sha256")?;
    let status_raw = flag_val(args, "--status").unwrap_or_else(|| "validado_no_publicado".to_string());
    let publication_status = PublicationStatus::parse_str(&status_raw).map_err(|e| e.to_string())?;
    let approved_by = flag_val(args, "--approved-by").filter(|s| !s.trim().is_empty());
    let prov = PromotionProvenance {
        source_capsule,
        run_id,
        result_sha256,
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
                   --capsule <capsule> --run-id <run_id> --result-sha256 <64hex>\n\
                   [--status <validado_no_publicado|publicado>] [--approved-by <name>]\n\
           verify  [--store-dir <dir>] [--hash <16hex>]\n\
           list    [--store-dir <dir>]\n\
           backfill-manifest --kbpack <legacy.kbpack.zip> [--sqlite <legacy.sqlite>]\n\
                   --capsule <capsule> --run-id <run_id> --result-sha256 <64hex>\n\
                   [--status <validado_no_publicado|publicado>] [--approved-by <name>]\n\
                   [--dry-run] [--force]"
    );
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
        "promote" => {
            let kbpack = match require_flag(rest, "--kbpack") {
                Ok(v) => PathBuf::from(v),
                Err(e) => {
                    eprintln!("error: {e}");
                    return ExitCode::from(2);
                }
            };
            let sqlite = flag_val(rest, "--sqlite").map(PathBuf::from);
            let store_dir = flag_val(rest, "--store-dir")
                .map(PathBuf::from)
                .unwrap_or_else(default_kb_overlay_store_dir);
            let prov = match build_provenance(rest) {
                Ok(p) => p,
                Err(e) => {
                    eprintln!("error: {e}");
                    return ExitCode::from(2);
                }
            };
            match promote_staged_overlay_to_store(&kbpack, sqlite.as_deref(), &store_dir, prov) {
                Ok(res) => print_json(&res),
                Err(e) => {
                    eprintln!("promote failed: {e}");
                    ExitCode::from(1)
                }
            }
        }
        "verify" => {
            let store_dir = flag_val(rest, "--store-dir")
                .map(PathBuf::from)
                .unwrap_or_else(default_kb_overlay_store_dir);
            let hash_filter = flag_val(rest, "--hash");
            match verify_overlay_store(&store_dir, hash_filter.as_deref()) {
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
            let store_dir = flag_val(rest, "--store-dir")
                .map(PathBuf::from)
                .unwrap_or_else(default_kb_overlay_store_dir);
            match list_overlay_store(&store_dir) {
                Ok(rep) => print_json(&rep),
                Err(e) => {
                    eprintln!("list failed: {e}");
                    ExitCode::from(1)
                }
            }
        }
        "backfill-manifest" => {
            let kbpack = match require_flag(rest, "--kbpack") {
                Ok(v) => PathBuf::from(v),
                Err(e) => {
                    eprintln!("error: {e}");
                    return ExitCode::from(2);
                }
            };
            let sqlite = flag_val(rest, "--sqlite").map(PathBuf::from);
            let dry_run = has_flag(rest, "--dry-run");
            let force = has_flag(rest, "--force");
            let prov = match build_provenance(rest) {
                Ok(p) => p,
                Err(e) => {
                    eprintln!("error: {e}");
                    return ExitCode::from(2);
                }
            };
            match backfill_overlay_manifest(&kbpack, sqlite.as_deref(), prov, dry_run, force) {
                Ok(rep) => print_json(&rep),
                Err(e) => {
                    eprintln!("backfill-manifest failed: {e}");
                    ExitCode::from(1)
                }
            }
        }
        other => {
            eprintln!("unknown subcommand '{other}' (expected: promote, verify, list, backfill-manifest)");
            ExitCode::from(2)
        }
    }
}
