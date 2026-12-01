#![forbid(unsafe_code)]

//! Offline sandboxed inspector for `.kbpack.zip` archives compiled by `craftbio-curator`
//! (verifies Rust `craftbio-kb/3.0` wire compatibility, `BiologicalContext v2` rules,
//! and `DataTier`/`IpTier` network-export boundaries).

use std::path::PathBuf;
use std::process::ExitCode;

use craftbio_kb::{
    LayeredKb, assert_pack_allowed_for_network, evaluate_context_rules, read_kbpack_sandboxed,
};
use craftbio_sandbox::{DEFAULT_MAX_FILE_BYTES, PathSandbox};
use serde_json::json;

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 3 {
        eprintln!("usage: craftbio-kb-inspect <sandbox_read_dir> <relative_pack.kbpack.zip>");
        return ExitCode::from(2);
    }
    let root = PathBuf::from(&args[1]);
    let rel = PathBuf::from(&args[2]);

    let sbx = match PathSandbox::new(Some(root), None, DEFAULT_MAX_FILE_BYTES) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("sandbox init failed: {e}");
            return ExitCode::from(1);
        }
    };
    let pack = match read_kbpack_sandboxed(&sbx, &rel) {
        Ok(p) => p,
        Err(e) => {
            eprintln!("kbpack decode failed: {e}");
            return ExitCode::from(1);
        }
    };

    let network_safe = assert_pack_allowed_for_network(&pack.manifest).is_ok();
    let mut study_policies = Vec::with_capacity(pack.studies.len());
    for st in &pack.studies {
        let validation = st.context.validate();
        let policy = evaluate_context_rules(&st.context);
        study_policies.push(json!({
            "study_id": st.study_id,
            "species": st.context.subject.species_label(),
            "validation_issues": validation.len(),
            "canvas_template": policy.canvas_template,
            "disable_intracellular_tf": policy.disable_intracellular_tf_regulons,
            "guardrail_codes": policy.preanalytical_guardrails.iter().map(|a| &a.code).collect::<Vec<_>>(),
            "figure_badges": policy.figure_badges,
            "figure_banner": policy.figure_metadata_banner,
        }));
    }

    let manifest = pack.manifest.clone();
    let mut kb = LayeredKb::new();
    kb.mount_pack(pack);

    let report = json!({
        "manifest": manifest,
        "network_export_allowed": network_safe,
        "mounted_studies": kb.study_count(),
        "has_private_overlay": kb.has_private_overlay(),
        "study_policies": study_policies,
    });
    match serde_json::to_string_pretty(&report) {
        Ok(s) => {
            println!("{s}");
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("json error: {e}");
            ExitCode::from(1)
        }
    }
}
