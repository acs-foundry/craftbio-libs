#![forbid(unsafe_code)]

//! `craftbio-pnt` — Canonical WP-01 CLI validator and append-only SHA-256 evidence ledger verifier.
//!
//! Subcommands:
//! - `craftbio-pnt validate <file> --schema <tipo> [--allowlist <file>] [--sandbox-root <dir>] [--json]`
//! - `craftbio-pnt ledger verify <path> [--allowlist <file>] [--sandbox-root <dir>] [--json]`
//! - `craftbio-pnt ledger append <path> --entity-file <file> --schema <tipo> --entry-id <id> --author <author> --source <src> [--event-type <type>] [--tool <tool>] [--tool-version <ver>] [--version <semver>] [--date <iso8601>] [--indication <ind>] [--target <sym>] [--gate-ref <gate>] [--negative] [--supersedes <entry_id>] [--allowlist <file>] [--sandbox-root <dir>]`
//! - `craftbio-pnt schemas`

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use craftbio_kb::pnt::{
    HumanTargetAllowlist, LEDGER_SCHEMA_VERSION, LedgerAppendRequest, LedgerProvenance,
    MAX_PNT_FILE_BYTES, PNT_SCHEMA_SEMVER, PNT_SCHEMA_VERSION, PntEntityKind, append_ledger_entry,
    read_text_bounded, validate_entity_file, verify_ledger_file,
};
use craftbio_sandbox::{PathSandbox, resolve_sandbox_roots};
use serde_json::json;

struct ParsedArgs {
    positionals: Vec<String>,
    values: BTreeMap<String, String>,
    bools: BTreeSet<String>,
}

impl ParsedArgs {
    fn parse(
        args: &[String],
        value_flags: &[&str],
        bool_flags: &[&str],
        max_positionals: usize,
    ) -> Result<Self, String> {
        let mut positionals = Vec::new();
        let mut values = BTreeMap::new();
        let mut bools = BTreeSet::new();
        let mut i = 0usize;
        while i < args.len() {
            let tok = args[i].as_str();
            if bool_flags.contains(&tok) {
                if !bools.insert(tok.to_string()) {
                    return Err(format!("duplicate flag {tok}"));
                }
                i += 1;
            } else if value_flags.contains(&tok) {
                let Some(val) = args.get(i + 1) else {
                    return Err(format!("flag {tok} requires a value"));
                };
                if val.starts_with("--") {
                    return Err(format!("flag {tok} requires a value, got flag '{val}'"));
                }
                if values.insert(tok.to_string(), val.clone()).is_some() {
                    return Err(format!("duplicate flag {tok}"));
                }
                i += 2;
            } else if tok.starts_with("--") {
                return Err(format!("unknown flag {tok}"));
            } else {
                if positionals.len() >= max_positionals {
                    return Err(format!("unexpected positional argument '{tok}'"));
                }
                positionals.push(tok.to_string());
                i += 1;
            }
        }
        Ok(Self {
            positionals,
            values,
            bools,
        })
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
            .ok_or_else(|| format!("missing required flag {flag}"))
    }
}

fn build_sandbox(flag_root: Option<&str>) -> Result<Option<PathSandbox>, String> {
    let explicit = flag_root.map(PathBuf::from);
    let (read_root, write_root) = resolve_sandbox_roots("CRAFTBIO_PNT", explicit.clone(), explicit);
    if read_root.is_none() && write_root.is_none() {
        return Ok(None);
    }
    PathSandbox::new(read_root, write_root, MAX_PNT_FILE_BYTES)
        .map(Some)
        .map_err(|e| format!("sandbox initialization failed: {e}"))
}

fn load_allowlist(
    flag_allowlist: Option<&str>,
    sandbox: Option<&PathSandbox>,
) -> Result<HumanTargetAllowlist, String> {
    if let Some(p) = flag_allowlist {
        let text = read_text_bounded(Path::new(p), sandbox)?;
        HumanTargetAllowlist::from_json_str(&text)
    } else {
        HumanTargetAllowlist::load_default()
    }
}

fn print_usage() {
    println!(
        "craftbio-pnt — WP-01 PNT/Campaign schema validator & append-only SHA-256 ledger CLI\n\
         \n\
         Usage:\n\
           craftbio-pnt validate <file> --schema <tipo> [--allowlist <file>] [--sandbox-root <dir>] [--json]\n\
           craftbio-pnt ledger verify <path> [--allowlist <file>] [--sandbox-root <dir>] [--json]\n\
           craftbio-pnt ledger append <path> --entity-file <file> --schema <tipo> --entry-id <id>\n\
                        --author <author> --source <src> [--event-type <type>] [--tool <tool>]\n\
                        [--tool-version <ver>] [--version <semver>] [--date <iso8601>]\n\
                        [--indication <ind>] [--target <sym>] [--gate-ref <gate>] [--negative]\n\
                        [--supersedes <entry_id>] [--notes <txt>] [--allowlist <file>] [--sandbox-root <dir>]\n\
           craftbio-pnt schemas\n\
         \n\
         Schemas ({PNT_SCHEMA_VERSION}, v{PNT_SCHEMA_SEMVER}):\n\
           ProtocolPNT, TherapeuticCandidate, Campaign, AssayResult, EvidenceItem, ModelCard, GateDecision, LedgerEntry"
    );
}

fn usage_err(msg: &str) -> ExitCode {
    eprintln!("error: {msg}");
    ExitCode::from(2)
}

fn cmd_validate(rest: &[String]) -> ExitCode {
    let parsed = match ParsedArgs::parse(
        rest,
        &["--schema", "--allowlist", "--sandbox-root"],
        &["--json"],
        1,
    ) {
        Ok(p) => p,
        Err(e) => return usage_err(&e),
    };
    let Some(file_arg) = parsed.positionals.first() else {
        return usage_err("missing required positional argument <file>");
    };
    let schema_raw = match parsed.require("--schema") {
        Ok(s) => s,
        Err(e) => return usage_err(&e),
    };
    let kind = match PntEntityKind::parse_str(&schema_raw) {
        Ok(k) => k,
        Err(e) => return usage_err(&e),
    };
    let sandbox = match build_sandbox(parsed.get("--sandbox-root")) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("error: {e}");
            return ExitCode::from(1);
        }
    };
    let allowlist = match load_allowlist(parsed.get("--allowlist"), sandbox.as_ref()) {
        Ok(a) => a,
        Err(e) => {
            eprintln!("error: {e}");
            return ExitCode::from(1);
        }
    };

    let report = validate_entity_file(Path::new(file_arg), kind, &allowlist, sandbox.as_ref());
    if parsed.has("--json") {
        if let Ok(s) = serde_json::to_string_pretty(&report) {
            println!("{s}");
        }
    } else if report.valid {
        let sha = report.canonical_sha256.as_deref().unwrap_or("");
        println!(
            "OK [{}] '{}' valid (canonical_sha256={sha})",
            report.schema, file_arg
        );
    } else {
        eprintln!(
            "INVALID [{}] '{}' ({} error(s)):",
            report.schema,
            file_arg,
            report.errors.len()
        );
        for err in &report.errors {
            let field = err.field.as_deref().unwrap_or("-");
            eprintln!("  - [{}] ({field}): {}", err.code, err.message);
        }
    }
    if report.valid {
        ExitCode::SUCCESS
    } else {
        ExitCode::from(1)
    }
}

fn cmd_ledger_verify(rest: &[String]) -> ExitCode {
    let parsed = match ParsedArgs::parse(rest, &["--allowlist", "--sandbox-root"], &["--json"], 1) {
        Ok(p) => p,
        Err(e) => return usage_err(&e),
    };
    let Some(ledger_arg) = parsed.positionals.first() else {
        return usage_err("missing required positional argument <path>");
    };
    let sandbox = match build_sandbox(parsed.get("--sandbox-root")) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("error: {e}");
            return ExitCode::from(1);
        }
    };
    let allowlist = match load_allowlist(parsed.get("--allowlist"), sandbox.as_ref()) {
        Ok(a) => a,
        Err(e) => {
            eprintln!("error: {e}");
            return ExitCode::from(1);
        }
    };

    let report = verify_ledger_file(Path::new(ledger_arg), &allowlist, sandbox.as_ref());
    if parsed.has("--json") {
        if let Ok(s) = serde_json::to_string_pretty(&report) {
            println!("{s}");
        }
    } else if report.valid {
        let chain = report.final_chain_sha256.as_deref().unwrap_or("");
        println!(
            "OK ledger '{}' verified: entries={}, negative_results={}, gate_decisions={}, final_chain_sha256={chain}",
            report.ledger_path,
            report.entries_checked,
            report.negative_results_preserved,
            report.gate_decisions_preserved
        );
    } else {
        eprintln!(
            "INVALID ledger '{}' ({} error(s)):",
            report.ledger_path,
            report.errors.len()
        );
        for err in &report.errors {
            let field = err.field.as_deref().unwrap_or("-");
            eprintln!("  - [{}] ({field}): {}", err.code, err.message);
        }
    }
    if report.valid {
        ExitCode::SUCCESS
    } else {
        ExitCode::from(1)
    }
}

fn cmd_ledger_append(rest: &[String]) -> ExitCode {
    let parsed = match ParsedArgs::parse(
        rest,
        &[
            "--entity-file",
            "--schema",
            "--entry-id",
            "--event-type",
            "--author",
            "--source",
            "--tool",
            "--tool-version",
            "--version",
            "--date",
            "--indication",
            "--target",
            "--gate-ref",
            "--supersedes",
            "--notes",
            "--allowlist",
            "--sandbox-root",
        ],
        &["--negative"],
        1,
    ) {
        Ok(p) => p,
        Err(e) => return usage_err(&e),
    };
    let Some(ledger_arg) = parsed.positionals.first() else {
        return usage_err("missing required positional argument <path>");
    };
    let entity_file = match parsed.require("--entity-file") {
        Ok(v) => v,
        Err(e) => return usage_err(&e),
    };
    let schema_raw = match parsed.require("--schema") {
        Ok(v) => v,
        Err(e) => return usage_err(&e),
    };
    let kind = match PntEntityKind::parse_str(&schema_raw) {
        Ok(k) => k,
        Err(e) => return usage_err(&e),
    };
    let entry_id = match parsed.require("--entry-id") {
        Ok(v) => v,
        Err(e) => return usage_err(&e),
    };
    let author = match parsed.require("--author") {
        Ok(v) => v,
        Err(e) => return usage_err(&e),
    };
    let source = match parsed.require("--source") {
        Ok(v) => v,
        Err(e) => return usage_err(&e),
    };

    let sandbox = match build_sandbox(parsed.get("--sandbox-root")) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("error: {e}");
            return ExitCode::from(1);
        }
    };
    let allowlist = match load_allowlist(parsed.get("--allowlist"), sandbox.as_ref()) {
        Ok(a) => a,
        Err(e) => {
            eprintln!("error: {e}");
            return ExitCode::from(1);
        }
    };
    let payload_text = match read_text_bounded(Path::new(&entity_file), sandbox.as_ref()) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("error: {e}");
            return ExitCode::from(1);
        }
    };
    let payload: serde_json::Value = match serde_json::from_str(&payload_text) {
        Ok(v) => v,
        Err(e) => {
            eprintln!("error: invalid entity JSON '{entity_file}': {e}");
            return ExitCode::from(1);
        }
    };

    let default_event = if kind == PntEntityKind::GateDecision {
        "gate_decision"
    } else if parsed.has("--negative") {
        "negative_result"
    } else if parsed.get("--supersedes").is_some() {
        "supersede"
    } else {
        "record"
    };

    let req = LedgerAppendRequest {
        entry_id,
        entity_type: kind,
        event_type: parsed
            .get("--event-type")
            .unwrap_or(default_event)
            .to_string(),
        author,
        date: parsed.get("--date").map(str::to_string),
        version: parsed.get("--version").unwrap_or("1.0.0").to_string(),
        provenance: LedgerProvenance {
            source,
            tool: parsed.get("--tool").unwrap_or("craftbio-pnt").to_string(),
            tool_version: parsed
                .get("--tool-version")
                .unwrap_or(env!("CARGO_PKG_VERSION"))
                .to_string(),
            source_sha256: None,
        },
        indication: parsed.get("--indication").map(str::to_string),
        human_target: parsed.get("--target").map(str::to_string),
        gate_ref: parsed.get("--gate-ref").map(str::to_string),
        is_negative_result: if parsed.has("--negative") {
            Some(true)
        } else {
            None
        },
        supersedes_entry_id: parsed.get("--supersedes").map(str::to_string),
        notes: parsed.get("--notes").map(str::to_string),
    };

    match append_ledger_entry(
        Path::new(ledger_arg),
        &payload,
        &req,
        &allowlist,
        sandbox.as_ref(),
    ) {
        Ok(entry) => {
            if let Ok(s) = serde_json::to_string_pretty(&entry) {
                println!("{s}");
            }
            ExitCode::SUCCESS
        }
        Err(errors) => {
            eprintln!("REJECTED ledger append ({} error(s)):", errors.len());
            for err in &errors {
                let field = err.field.as_deref().unwrap_or("-");
                eprintln!("  - [{}] ({field}): {}", err.code, err.message);
            }
            ExitCode::from(1)
        }
    }
}

fn cmd_schemas() -> ExitCode {
    let list: Vec<serde_json::Value> = PntEntityKind::all()
        .iter()
        .map(|k| {
            json!({
                "name": k.canonical_name(),
                "schema_file": k.schema_filename(),
                "schema_version": match *k {
                    PntEntityKind::LedgerEntry => LEDGER_SCHEMA_VERSION,
                    PntEntityKind::ProductionPNT => craftbio_kb::pnt::PRODUCTION_PNT_SCHEMA_VERSION,
                    PntEntityKind::CampaignState => craftbio_kb::pnt::CAMPAIGN_STATE_SCHEMA_VERSION,
                    PntEntityKind::ContractEnvelope => craftbio_kb::pnt::CONTRACT_ENVELOPE_SCHEMA_VERSION,
                    _ => PNT_SCHEMA_VERSION,
                },
                "version": match *k {
                    PntEntityKind::ProductionPNT => "1.1.0",
                    PntEntityKind::CampaignState => "1.2.0",
                    PntEntityKind::ContractEnvelope => "1.0.0",
                    _ => PNT_SCHEMA_SEMVER,
                },
            })
        })
        .collect();
    if let Ok(s) = serde_json::to_string_pretty(&json!({ "schemas": list })) {
        println!("{s}");
    }
    ExitCode::SUCCESS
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
    if matches!(cmd, "--version" | "-V" | "version") {
        println!("craftbio-pnt {}", env!("CARGO_PKG_VERSION"));
        return ExitCode::SUCCESS;
    }
    match cmd {
        "validate" => cmd_validate(&args[2..]),
        "ledger" => {
            let Some(sub) = args.get(2).map(String::as_str) else {
                return usage_err("missing ledger subcommand (expected: verify, append)");
            };
            match sub {
                "verify" => cmd_ledger_verify(&args[3..]),
                "append" => cmd_ledger_append(&args[3..]),
                other => usage_err(&format!(
                    "unknown ledger subcommand '{other}' (expected: verify, append)"
                )),
            }
        }
        "schemas" => cmd_schemas(),
        other => usage_err(&format!(
            "unknown subcommand '{other}' (expected: validate, ledger, schemas)"
        )),
    }
}
