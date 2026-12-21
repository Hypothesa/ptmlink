//! Records the git commit of the build for the manifest (`ptmlink::io::GIT_COMMIT`).
//!
//! The commit is read with `git rev-parse HEAD` only when `.git` is in the crate's own folder, so a crate unpacked from
//! crates.io, a source tarball or a `cargo package` copy under another repository's `target/` gets no commit instead
//! of the wrong one. Any failure (no git, no repository) leaves the variable unset, and the manifest says `null`.

use std::path::Path;
use std::process::Command;

fn main() {
    let dir = std::env::var("CARGO_MANIFEST_DIR").unwrap_or_else(|_| ".".into());
    let git = Path::new(&dir).join(".git");
    println!("cargo:rerun-if-changed=build.rs");
    if git.exists() {
        // Rebuild when the checked-out commit moves.
        println!("cargo:rerun-if-changed={}", git.join("HEAD").display());
        if let Ok(head) = std::fs::read_to_string(git.join("HEAD")) {
            if let Some(r) = head.trim().strip_prefix("ref: ") {
                println!("cargo:rerun-if-changed={}", git.join(r).display());
            }
        }
        let out = Command::new("git")
            .args(["rev-parse", "HEAD"])
            .current_dir(&dir)
            .output();
        if let Ok(o) = out {
            let sha = String::from_utf8_lossy(&o.stdout).trim().to_string();
            let hex = sha.len() == 40 && sha.bytes().all(|b| b.is_ascii_hexdigit());
            if o.status.success() && hex {
                println!("cargo:rustc-env=PTMLINK_GIT_COMMIT={sha}");
            }
        }
    }
}
