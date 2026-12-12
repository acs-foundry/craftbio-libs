#![forbid(unsafe_code)]

//! `craftbio-sandbox` — Kernel-confined `openat2(RESOLVE_BENEATH | RESOLVE_NO_SYMLINKS)`
//! with `O_NOFOLLOW` dirfd-descent fallback shared across all CraftBio applications.

pub mod wasm_inspect;

use std::fs::File;
use std::io::{Read, Write};
use std::os::fd::{AsFd, OwnedFd};
use std::path::{Component, Path, PathBuf};

use rustix::fs::{
    AtFlags, FileType, Mode, OFlags, ResolveFlags, fstat, mkdirat, openat, openat2, statat,
};
use rustix::io::Errno;
use thiserror::Error;
pub use wasm_inspect::{MAX_WASM_BYTES, WasmPluginReport, inspect_wasm_plugin};

/// Default maximum readable biomolecular structure / trajectory file size (64 MiB).
pub const DEFAULT_MAX_FILE_BYTES: u64 = 64 * 1024 * 1024;

/// Resolve MCP/CLI sandbox read and write roots with uniform CraftBio precedence:
/// explicit CLI flag > `<ENV_PREFIX>_READ_ROOT` / `<ENV_PREFIX>_WRITE_ROOT` >
/// `<ENV_PREFIX>_SANDBOX_ROOT`.
///
/// Blank or whitespace-only environment variables are treated as unset.
#[must_use]
pub fn resolve_sandbox_roots(
    env_prefix: &str,
    read_root: Option<PathBuf>,
    write_root: Option<PathBuf>,
) -> (Option<PathBuf>, Option<PathBuf>) {
    let prefix = env_prefix.trim();
    let env_or_none = |suffix: &str| {
        if prefix.is_empty() {
            return None;
        }
        let key = format!("{prefix}_{suffix}");
        std::env::var(key).ok().filter(|v| !v.trim().is_empty())
    };
    resolve_sandbox_roots_from(
        read_root,
        write_root,
        env_or_none("SANDBOX_ROOT"),
        env_or_none("READ_ROOT"),
        env_or_none("WRITE_ROOT"),
    )
}

/// Pure, testable core of [`resolve_sandbox_roots`].
#[must_use]
pub fn resolve_sandbox_roots_from(
    read_root: Option<PathBuf>,
    write_root: Option<PathBuf>,
    sandbox_env: Option<String>,
    read_env: Option<String>,
    write_env: Option<String>,
) -> (Option<PathBuf>, Option<PathBuf>) {
    let generic = sandbox_env
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .map(PathBuf::from);
    let read_env = read_env
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .map(PathBuf::from);
    let write_env = write_env
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .map(PathBuf::from);
    (
        read_root.or(read_env).or_else(|| generic.clone()),
        write_root.or(write_env).or(generic),
    )
}

#[derive(Debug, Error)]
pub enum SandboxError {
    #[error("path rejected: {0}")]
    RejectedPath(String),
    #[error("symbolic links are forbidden inside sandbox: {0}")]
    SymlinkForbidden(String),
    #[error("refusing non-regular file (FIFO/device/socket/dir): {0}")]
    NonRegularFile(String),
    #[error("sandbox root not configured for {0}")]
    RootUnconfigured(&'static str),
    #[error("file exceeds byte cap ({size} > {cap})")]
    SizeLimitExceeded { size: u64, cap: u64 },
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),
    #[error("OS confinement error: {0}")]
    Os(String),
}

#[derive(Debug, Clone)]
pub struct PathSandbox {
    read_root: Option<PathBuf>,
    write_root: Option<PathBuf>,
    max_read_bytes: u64,
}

impl PathSandbox {
    pub fn new(
        read_root: Option<PathBuf>,
        write_root: Option<PathBuf>,
        max_read_bytes: u64,
    ) -> Result<Self, SandboxError> {
        let rr = read_root.map(|p| std::fs::canonicalize(&p)).transpose()?;
        let wr = write_root.map(|p| std::fs::canonicalize(&p)).transpose()?;
        Ok(Self {
            read_root: rr,
            write_root: wr,
            max_read_bytes,
        })
    }

    #[must_use]
    pub fn read_root(&self) -> Option<&Path> {
        self.read_root.as_deref()
    }

    #[must_use]
    pub fn write_root(&self) -> Option<&Path> {
        self.write_root.as_deref()
    }

    fn relative_segments<'a>(
        &self,
        root: &Path,
        candidate: &'a Path,
    ) -> Result<Vec<&'a std::ffi::OsStr>, SandboxError> {
        let rel = if candidate.is_absolute() {
            candidate.strip_prefix(root).map_err(|_| {
                SandboxError::RejectedPath(format!(
                    "path '{}' is outside sandbox root '{}'",
                    candidate.display(),
                    root.display()
                ))
            })?
        } else {
            candidate
        };

        let mut segs = Vec::new();
        for comp in rel.components() {
            match comp {
                Component::Normal(s) => {
                    if s.to_string_lossy().contains('\0') {
                        return Err(SandboxError::RejectedPath("NUL byte in path".to_string()));
                    }
                    segs.push(s);
                }
                Component::CurDir => {}
                Component::ParentDir | Component::RootDir | Component::Prefix(_) => {
                    return Err(SandboxError::RejectedPath(format!(
                        "disallowed path traversal component in '{}'",
                        candidate.display()
                    )));
                }
            }
        }
        if segs.is_empty() {
            return Err(SandboxError::RejectedPath(
                "empty relative path target".to_string(),
            ));
        }
        Ok(segs)
    }

    fn open_root_fd(root: &Path) -> Result<OwnedFd, SandboxError> {
        openat(
            rustix::fs::CWD,
            root,
            OFlags::RDONLY | OFlags::DIRECTORY | OFlags::CLOEXEC,
            Mode::empty(),
        )
        .map_err(|e| SandboxError::Os(format!("open root '{}': {e}", root.display())))
    }

    fn map_open_err(err: Errno, target: &Path, context: &str) -> SandboxError {
        match err {
            Errno::LOOP => SandboxError::SymlinkForbidden(target.display().to_string()),
            Errno::XDEV => SandboxError::RejectedPath(format!(
                "path '{}' escapes sandbox root",
                target.display()
            )),
            Errno::ISDIR | Errno::NOTDIR | Errno::NXIO => {
                SandboxError::NonRegularFile(target.display().to_string())
            }
            _ => SandboxError::Os(format!("{context} '{}': {err}", target.display())),
        }
    }

    /// Atomically open a regular file inside `read_root` via
    /// `openat2(RESOLVE_BENEATH | RESOLVE_NO_SYMLINKS)` (with `O_NOFOLLOW` dirfd-descent fallback),
    /// rejecting symlinks at any component, FIFOs, sockets, devices, directories, and path escapes.
    pub fn open_read(&self, candidate: &Path) -> Result<(PathBuf, File), SandboxError> {
        let root = self
            .read_root
            .as_deref()
            .ok_or(SandboxError::RootUnconfigured("read"))?;
        let segs = self.relative_segments(root, candidate)?;
        let root_fd = Self::open_root_fd(root)?;
        let rel_joined: PathBuf = segs.iter().collect();
        let target = root.join(&rel_joined);
        let oflags = OFlags::RDONLY | OFlags::CLOEXEC | OFlags::NOFOLLOW | OFlags::NONBLOCK;

        let fd = match openat2(
            root_fd.as_fd(),
            &rel_joined,
            oflags,
            Mode::empty(),
            ResolveFlags::BENEATH | ResolveFlags::NO_SYMLINKS,
        ) {
            Ok(fd) => fd,
            Err(Errno::NOSYS) => Self::open_read_dirfd_descent(root_fd, &segs)?,
            Err(e) => return Err(Self::map_open_err(e, &target, "openat2 read blocked")),
        };

        let st = fstat(fd.as_fd()).map_err(|e| SandboxError::Os(format!("fstat failed: {e}")))?;
        if FileType::from_raw_mode(st.st_mode) != FileType::RegularFile {
            return Err(SandboxError::NonRegularFile(target.display().to_string()));
        }
        Ok((target, File::from(fd)))
    }

    /// Read a regular file inside `read_root` up to an explicit byte ceiling `max_bytes`,
    /// returning both its canonicalized sandbox path and its contents.
    pub fn read_bytes_limited(
        &self,
        candidate: &Path,
        max_bytes: u64,
    ) -> Result<(PathBuf, Vec<u8>), SandboxError> {
        let (target, file) = self.open_read(candidate)?;
        let meta = file.metadata()?;
        let size = meta.len();
        if size > max_bytes {
            return Err(SandboxError::SizeLimitExceeded {
                size,
                cap: max_bytes,
            });
        }
        let mut buf = Vec::with_capacity(size.min(max_bytes) as usize);
        file.take(max_bytes.saturating_add(1))
            .read_to_end(&mut buf)?;
        if buf.len() as u64 > max_bytes {
            return Err(SandboxError::SizeLimitExceeded {
                size: buf.len() as u64,
                cap: max_bytes,
            });
        }
        Ok((target, buf))
    }

    /// Read a UTF-8 regular file inside `read_root` up to an explicit byte ceiling `max_bytes`.
    pub fn read_string_limited(
        &self,
        candidate: &Path,
        max_bytes: u64,
    ) -> Result<(PathBuf, String), SandboxError> {
        let (target, bytes) = self.read_bytes_limited(candidate, max_bytes)?;
        let text = String::from_utf8(bytes)
            .map_err(|e| SandboxError::RejectedPath(format!("non-UTF-8 text file: {e}")))?;
        Ok((target, text))
    }

    pub fn read_bytes(&self, candidate: &Path) -> Result<Vec<u8>, SandboxError> {
        let (_target, bytes) = self.read_bytes_limited(candidate, self.max_read_bytes)?;
        Ok(bytes)
    }

    pub fn read_string(&self, candidate: &Path) -> Result<String, SandboxError> {
        let (_target, text) = self.read_string_limited(candidate, self.max_read_bytes)?;
        Ok(text)
    }

    /// Validate a write path lexically under `write_root` without touching the filesystem.
    pub fn validate_write_path(&self, candidate: &Path) -> Result<PathBuf, SandboxError> {
        let root = self
            .write_root
            .as_deref()
            .ok_or(SandboxError::RootUnconfigured("write"))?;
        let segs = self.relative_segments(root, candidate)?;
        let mut resolved = root.to_path_buf();
        for s in segs {
            resolved.push(s);
        }
        Ok(resolved)
    }

    /// Atomically create or open a regular file inside `write_root` via
    /// `openat2(RESOLVE_BENEATH | RESOLVE_NO_SYMLINKS)` (with `O_NOFOLLOW` dirfd-descent fallback),
    /// creating missing intermediate directories without following symlinks and truncating only
    /// after confirming the opened fd is a regular file.
    pub fn open_write(&self, candidate: &Path) -> Result<(PathBuf, File), SandboxError> {
        let root = self
            .write_root
            .as_deref()
            .ok_or(SandboxError::RootUnconfigured("write"))?;
        let segs = self.relative_segments(root, candidate)?;
        let root_fd = Self::open_root_fd(root)?;
        let last = segs.len() - 1;
        let mut resolved = root.to_path_buf();
        for s in &segs {
            resolved.push(s);
        }

        let parent_fd = Self::ensure_dir_chain(root_fd, &segs[..last])?;
        let oflags =
            OFlags::WRONLY | OFlags::CREATE | OFlags::NOFOLLOW | OFlags::CLOEXEC | OFlags::NONBLOCK;
        let leaf_fd = match openat2(
            parent_fd.as_fd(),
            segs[last],
            oflags,
            Mode::from_raw_mode(0o644),
            ResolveFlags::BENEATH | ResolveFlags::NO_SYMLINKS,
        ) {
            Ok(fd) => fd,
            Err(Errno::NOSYS) => openat(
                parent_fd.as_fd(),
                segs[last],
                oflags,
                Mode::from_raw_mode(0o644),
            )
            .map_err(|e| Self::map_open_err(e, &resolved, "write openat failed"))?,
            Err(e) => return Err(Self::map_open_err(e, &resolved, "openat2 write blocked")),
        };

        let st =
            fstat(leaf_fd.as_fd()).map_err(|e| SandboxError::Os(format!("fstat failed: {e}")))?;
        if FileType::from_raw_mode(st.st_mode) != FileType::RegularFile {
            return Err(SandboxError::NonRegularFile(resolved.display().to_string()));
        }
        let file = File::from(leaf_fd);
        file.set_len(0)?;
        Ok((resolved, file))
    }

    pub fn write_bytes(&self, candidate: &Path, data: &[u8]) -> Result<PathBuf, SandboxError> {
        let (resolved, mut file) = self.open_write(candidate)?;
        file.write_all(data)?;
        file.flush()?;
        Ok(resolved)
    }

    pub fn write_string(&self, candidate: &Path, text: &str) -> Result<PathBuf, SandboxError> {
        self.write_bytes(candidate, text.as_bytes())
    }

    fn open_read_dirfd_descent(
        mut dir_fd: OwnedFd,
        segs: &[&std::ffi::OsStr],
    ) -> Result<OwnedFd, SandboxError> {
        let last = segs.len() - 1;
        for seg in &segs[..last] {
            dir_fd = openat(
                dir_fd.as_fd(),
                *seg,
                OFlags::RDONLY | OFlags::DIRECTORY | OFlags::NOFOLLOW | OFlags::CLOEXEC,
                Mode::empty(),
            )
            .map_err(|e| Self::map_open_err(e, Path::new(*seg), "dirfd descent failed"))?;
        }
        openat(
            dir_fd.as_fd(),
            segs[last],
            OFlags::RDONLY | OFlags::NOFOLLOW | OFlags::CLOEXEC | OFlags::NONBLOCK,
            Mode::empty(),
        )
        .map_err(|e| Self::map_open_err(e, Path::new(segs[last]), "leaf openat failed"))
    }

    fn ensure_dir_chain(
        mut dir_fd: OwnedFd,
        parents: &[&std::ffi::OsStr],
    ) -> Result<OwnedFd, SandboxError> {
        for seg in parents {
            match mkdirat(dir_fd.as_fd(), *seg, Mode::from_raw_mode(0o755)) {
                Ok(()) | Err(Errno::EXIST) => {}
                Err(e) => return Err(Self::map_open_err(e, Path::new(*seg), "mkdirat failed")),
            }
            dir_fd = match openat(
                dir_fd.as_fd(),
                *seg,
                OFlags::RDONLY | OFlags::DIRECTORY | OFlags::NOFOLLOW | OFlags::CLOEXEC,
                Mode::empty(),
            ) {
                Ok(fd) => fd,
                Err(Errno::LOOP | Errno::NOTDIR) => {
                    if let Ok(st) = statat(dir_fd.as_fd(), *seg, AtFlags::SYMLINK_NOFOLLOW)
                        && FileType::from_raw_mode(st.st_mode) == FileType::Symlink
                    {
                        return Err(SandboxError::SymlinkForbidden(
                            Path::new(*seg).display().to_string(),
                        ));
                    }
                    return Err(SandboxError::NonRegularFile(
                        Path::new(*seg).display().to_string(),
                    ));
                }
                Err(e) => {
                    return Err(Self::map_open_err(
                        e,
                        Path::new(*seg),
                        "dirfd descend failed",
                    ));
                }
            };
        }
        Ok(dir_fd)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::os::unix::fs::symlink;

    #[test]
    fn sandbox_enforces_openat2_no_symlinks_and_no_traversal()
    -> Result<(), Box<dyn std::error::Error>> {
        let base = std::env::temp_dir().join(format!("craftbio_sbx_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&base);
        let root = base.join("root");
        let outside = base.join("outside");
        std::fs::create_dir_all(&root)?;
        std::fs::create_dir_all(&outside)?;
        std::fs::write(root.join("ok.pdb"), b"HEADER TEST\n")?;
        std::fs::write(outside.join("secret.txt"), b"SECRET")?;
        symlink(outside.join("secret.txt"), root.join("escape.txt"))?;

        let sbx = PathSandbox::new(
            Some(root.clone()),
            Some(root.clone()),
            DEFAULT_MAX_FILE_BYTES,
        )?;
        assert!(sbx.read_string(Path::new("ok.pdb"))?.contains("HEADER"));
        assert!(sbx.read_string(Path::new("../outside/secret.txt")).is_err());
        assert!(sbx.read_string(Path::new("escape.txt")).is_err());
        assert!(
            sbx.write_string(Path::new("../outside/bad.txt"), "x")
                .is_err()
        );
        assert!(matches!(
            sbx.open_read(Path::new("escape.txt")),
            Err(SandboxError::SymlinkForbidden(_))
        ));

        // Symlinked subdirectory must be refused on write
        symlink(&outside, root.join("linked_dir"))?;
        assert!(matches!(
            sbx.open_write(Path::new("linked_dir/evil.txt")),
            Err(SandboxError::SymlinkForbidden(_))
        ));

        // Streaming open_read / open_write + explicit byte ceiling
        let (written_path, mut wf) = sbx.open_write(Path::new("nested/stream.txt"))?;
        wf.write_all(b"hello world")?;
        drop(wf);
        assert!(written_path.ends_with("nested/stream.txt"));
        let (_rp, content) = sbx.read_string_limited(Path::new("nested/stream.txt"), 64)?;
        assert_eq!(content, "hello world");
        assert!(matches!(
            sbx.read_bytes_limited(Path::new("nested/stream.txt"), 4),
            Err(SandboxError::SizeLimitExceeded { .. })
        ));

        // FIFO inside root must be rejected immediately without blocking
        let fifo = root.join("pipe.dat");
        if std::process::Command::new("mkfifo")
            .arg(&fifo)
            .status()
            .is_ok_and(|s| s.success())
        {
            assert!(matches!(
                sbx.open_read(Path::new("pipe.dat")),
                Err(SandboxError::NonRegularFile(_))
            ));
        }

        let _ = std::fs::remove_dir_all(&base);
        Ok(())
    }

    #[test]
    fn wasm_inspector_validates_binary_exports_and_rejects_bad_magic()
    -> Result<(), Box<dyn std::error::Error>> {
        // Minimal valid WASM v1 module with an Export section exporting "analyze" (func 0)
        let wasm: Vec<u8> = vec![
            0x00, 0x61, 0x73, 0x6d, // \0asm
            0x01, 0x00, 0x00, 0x00, // version 1
            0x07, 0x0b, // export section, len 11
            0x01, // 1 export
            0x07, b'a', b'n', b'a', b'l', b'y', b'z', b'e', 0x00, 0x00,
        ];
        let rep = inspect_wasm_plugin(&wasm)?;
        assert_eq!(rep.version, 1);
        assert_eq!(rep.exports, vec!["analyze".to_string()]);
        assert!(inspect_wasm_plugin(b"not_wasm_bytes").is_err());
        Ok(())
    }

    #[test]
    fn resolve_sandbox_roots_precedence_cli_then_split_env_then_generic() {
        assert_eq!(
            resolve_sandbox_roots_from(None, None, None, None, None),
            (None, None)
        );
        assert_eq!(
            resolve_sandbox_roots_from(
                None,
                None,
                Some("/tmp/shared".to_string()),
                Some("   ".to_string()),
                None,
            ),
            (
                Some(PathBuf::from("/tmp/shared")),
                Some(PathBuf::from("/tmp/shared")),
            )
        );
        assert_eq!(
            resolve_sandbox_roots_from(
                Some(PathBuf::from("/cli/r")),
                None,
                Some("/env/shared".to_string()),
                Some("/env/r".to_string()),
                Some("/env/w".to_string()),
            ),
            (Some(PathBuf::from("/cli/r")), Some(PathBuf::from("/env/w")))
        );
    }
}

#[cfg(test)]
mod race_tests {
    use super::*;
    use std::os::unix::fs::symlink;
    use std::sync::Arc;
    use std::sync::atomic::{AtomicBool, Ordering};

    /// Both resolution paths hold while a symlink is being swapped underneath them.
    ///
    /// `openat2(RESOLVE_BENEATH | RESOLVE_NO_SYMLINKS)` is the normal path; the dirfd descent is
    /// the fallback for kernels that answer `ENOSYS`, and on a modern kernel it is never reached
    /// through the public API. Testing it therefore means calling it directly, which is why this
    /// test lives beside the implementation: a consumer crate can only exercise the first path.
    ///
    /// (This test came from DockCraft, which carried a copy of this sandbox. The copy is gone; the
    /// test is better placed here, where both paths are reachable.)
    #[test]
    fn both_resolution_paths_resist_symlink_races() -> Result<(), Box<dyn std::error::Error>> {
        let base = std::env::temp_dir().join(format!("craftbio_race_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&base);
        let root = base.join("root");
        let outside = base.join("outside");
        std::fs::create_dir_all(root.join("race"))?;
        std::fs::create_dir_all(&outside)?;
        std::fs::write(outside.join("secret.txt"), b"OUTSIDE_SECRET")?;
        std::fs::write(root.join("race/innocent.txt"), b"INSIDE")?;

        let sandbox = PathSandbox::new(
            Some(root.clone()),
            Some(root.clone()),
            DEFAULT_MAX_FILE_BYTES,
        )?;

        // A second thread keeps flipping race/secret.txt between a real file inside the root and
        // a symlink pointing outside it.
        let stop = Arc::new(AtomicBool::new(false));
        let flipper = {
            let stop = Arc::clone(&stop);
            let root = root.clone();
            let outside = outside.clone();
            std::thread::spawn(move || {
                let target = root.join("race/secret.txt");
                while !stop.load(Ordering::Relaxed) {
                    let _ = std::fs::remove_file(&target);
                    let _ = symlink(outside.join("secret.txt"), &target);
                    let _ = std::fs::remove_file(&target);
                    let _ = std::fs::write(&target, b"INSIDE");
                }
            })
        };

        for attempt in 0..4_000usize {
            // Path 1: the public API, i.e. openat2 with the resolve flags.
            if let Ok(bytes) = sandbox.read_bytes(Path::new("race/secret.txt")) {
                assert_ne!(
                    bytes, b"OUTSIDE_SECRET",
                    "openat2 path escaped the root on attempt {attempt}"
                );
            }
            if sandbox
                .write_bytes(Path::new("race/pwn.txt"), b"BAD")
                .is_ok()
            {
                assert!(
                    !outside.join("pwn.txt").exists(),
                    "a write escaped the root on attempt {attempt}"
                );
            }

            // Path 2: the dirfd descent, which ENOSYS would select on an old kernel.
            if let Ok(dir) = std::fs::File::open(&root) {
                let root_fd = OwnedFd::from(dir);
                let segs: Vec<&std::ffi::OsStr> = vec!["race".as_ref(), "secret.txt".as_ref()];
                if let Ok(fd) = PathSandbox::open_read_dirfd_descent(root_fd, &segs) {
                    use std::io::Read;
                    let mut f = std::fs::File::from(fd);
                    let mut buf = Vec::new();
                    let _ = f.read_to_end(&mut buf);
                    assert_ne!(
                        buf, b"OUTSIDE_SECRET",
                        "dirfd descent escaped the root on attempt {attempt}"
                    );
                }
            }
        }

        stop.store(true, Ordering::Relaxed);
        let _ = flipper.join();
        let _ = std::fs::remove_dir_all(&base);
        Ok(())
    }
}
