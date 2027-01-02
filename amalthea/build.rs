use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

const CUDA_RAMAN_MAX_OSCILLATORS: usize = 64;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CudaBuildMode {
    Off,
    Auto,
    Required,
}

fn main() {
    println!("cargo:rerun-if-changed=src/kernels.cu");
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-env-changed=AMALTHEA_CUDA_BUILD");
    println!("cargo:rerun-if-env-changed=AMALTHEA_REQUIRE_CUDA_TESTS");
    println!("cargo:rerun-if-env-changed=NVCC");
    println!("cargo:rerun-if-env-changed=CUDA_HOME");
    println!("cargo:rerun-if-env-changed=CUDA_PATH");

    let out_dir = PathBuf::from(env::var("OUT_DIR").unwrap());
    let dest_path = out_dir.join("kernels.ptx");
    let require_cuda_tests =
        env::var("AMALTHEA_REQUIRE_CUDA_TESTS").is_ok_and(|value| value == "1");
    let cuda_mode = cuda_build_mode(
        env::var("AMALTHEA_CUDA_BUILD").ok().as_deref(),
        require_cuda_tests,
    )
    .unwrap_or_else(|message| panic!("{message}"));

    write_cuda_raman_limits(&out_dir).expect("failed to write CUDA Raman capacity contract");

    let nvcc = (cuda_mode != CudaBuildMode::Off).then(find_nvcc).flatten();
    if let Err(message) = configure_cuda(cuda_mode, nvcc.as_deref(), &dest_path) {
        panic!("{message}");
    }
}

fn cuda_build_mode(value: Option<&str>, require_cuda_tests: bool) -> Result<CudaBuildMode, String> {
    if require_cuda_tests {
        return Ok(CudaBuildMode::Required);
    }
    match value.unwrap_or("auto").trim().to_ascii_lowercase().as_str() {
        "off" => Ok(CudaBuildMode::Off),
        "auto" => Ok(CudaBuildMode::Auto),
        "required" => Ok(CudaBuildMode::Required),
        value => Err(format!(
            "invalid AMALTHEA_CUDA_BUILD={value:?}; expected off, auto, or required"
        )),
    }
}

fn write_cuda_raman_limits(out_dir: &Path) -> std::io::Result<()> {
    fs::write(
        out_dir.join("cuda_raman_limits.h"),
        format!("#define AMALTHEA_CUDA_RAMAN_MAX_OSCILLATORS {CUDA_RAMAN_MAX_OSCILLATORS}\n"),
    )?;
    fs::write(
        out_dir.join("cuda_raman_limits.rs"),
        format!("pub const CUDA_RAMAN_MAX_OSCILLATORS: usize = {CUDA_RAMAN_MAX_OSCILLATORS};\n"),
    )
}

fn find_nvcc() -> Option<PathBuf> {
    if let Some(nvcc) = env::var_os("NVCC") {
        return Some(PathBuf::from(nvcc));
    }
    for root_var in ["CUDA_HOME", "CUDA_PATH"] {
        if let Some(root) = env::var_os(root_var) {
            let candidate = PathBuf::from(root).join("bin").join(if cfg!(windows) {
                "nvcc.exe"
            } else {
                "nvcc"
            });
            if candidate.is_file() {
                return Some(candidate);
            }
        }
    }
    let conventional = PathBuf::from("/usr/local/cuda/bin/nvcc");
    if conventional.is_file() {
        return Some(conventional);
    }
    Command::new("nvcc")
        .arg("--version")
        .status()
        .ok()
        .filter(|status| status.success())
        .map(|_| PathBuf::from("nvcc"))
}

fn configure_cuda(
    mode: CudaBuildMode,
    nvcc: Option<&Path>,
    dest_path: &Path,
) -> Result<(), String> {
    match mode {
        CudaBuildMode::Off => write_dummy_ptx(dest_path)
            .map_err(|error| format!("failed to write CPU-only PTX marker: {error}")),
        CudaBuildMode::Auto => compile_or_fallback(nvcc, dest_path, false),
        CudaBuildMode::Required => compile_or_fallback(nvcc, dest_path, true),
    }
}

fn compile_or_fallback(
    nvcc: Option<&Path>,
    dest_path: &Path,
    require_cuda: bool,
) -> Result<(), String> {
    let failure = match nvcc {
        Some(nvcc) => {
            let status = match std::fs::remove_file(dest_path) {
                Ok(()) => run_nvcc(nvcc, dest_path),
                Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
                    run_nvcc(nvcc, dest_path)
                }
                Err(error) => return Err(format!("failed to clear prior PTX output: {error}")),
            };
            match status {
                Ok(status) if status.success() && is_real_ptx(dest_path) => return Ok(()),
                Ok(status) if status.success() => {
                    "nvcc reported success but did not produce real PTX".to_owned()
                }
                Ok(status) => format!("nvcc compilation failed with status {status}"),
                Err(error) => format!("failed to invoke nvcc: {error}"),
            }
        }
        None => "nvcc compiler not found".to_owned(),
    };

    if require_cuda {
        return Err(format!(
            "CUDA support is required but nvcc did not produce real PTX: {failure}. \
             Set NVCC or CUDA_HOME/CUDA_PATH to a working CUDA toolkit, or use \
             AMALTHEA_CUDA_BUILD=off for a CPU-only build"
        ));
    }

    println!("cargo:warning={failure}; creating dummy PTX for CPU-only build");
    write_dummy_ptx(dest_path).map_err(|error| format!("failed to write dummy PTX: {error}"))
}

fn run_nvcc(nvcc: &Path, dest_path: &Path) -> std::io::Result<std::process::ExitStatus> {
    Command::new(nvcc)
        .args(["--ptx", "-I"])
        .arg(dest_path.parent().unwrap_or_else(|| Path::new(".")))
        .args(["src/kernels.cu", "-o"])
        .arg(dest_path)
        .status()
}

fn is_real_ptx(path: &Path) -> bool {
    std::fs::read_to_string(path).is_ok_and(|ptx| {
        ptx.contains(".version")
            && ptx.contains(".target")
            && ptx.contains(".address_size")
            && ptx.contains(".visible .entry")
    })
}

fn write_dummy_ptx(dest_path: &Path) -> std::io::Result<()> {
    // Keep include_str! valid for CPU-only development; strict CUDA mode never reaches this path.
    std::fs::write(dest_path, "// DUMMY PTX\n")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_directory::TestDirectory;

    const REAL: &str =
        ".version 8.0\n.target sm_80\n.address_size 64\n.visible .entry kernel() {}\n";
    const DUMMY: &str = "// DUMMY PTX\n";

    // A concurrent spawn can inherit a writable descriptor for a script
    // until exec, causing ETXTBSY even with separate directories. Hold
    // this across script creation and every spawn in this test binary.
    fn lock_compiler_fixture() -> std::sync::MutexGuard<'static, ()> {
        static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
        LOCK.lock().unwrap_or_else(|err| err.into_inner())
    }

    // A missing executable cannot distinguish "never invoked" from
    // "tried, failed, then fell back". Record an observable invocation.
    fn compiler(directory: &Path) -> PathBuf {
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            let path = directory.join("nvcc");
            fs::write(
                &path,
                r#"#!/bin/sh
set -eu
test "$1" = "--ptx"
test "$2" = "-I"
test "$4" = "src/kernels.cu"
test "$5" = "-o"
echo invoked > "$3/invoked"
if test -f "$3/source"; then cp "$3/source" "$6"; fi
"#,
            )
            .unwrap();
            fs::set_permissions(&path, fs::Permissions::from_mode(0o700)).unwrap();
            path
        }
        #[cfg(windows)]
        {
            let path = directory.join("nvcc.cmd");
            fs::write(
                &path,
                "@echo off\r\necho invoked > \"%~3\\invoked\"\r\nif exist \"%~3\\source\" copy /y \"%~3\\source\" \"%~6\" >nul\r\nexit /b 0\r\n",
            )
            .unwrap();
            path
        }
    }

    #[test]
    fn cpu_only_build_writes_dummy_ptx_without_nvcc() {
        let directory = TestDirectory::new();
        let dest = directory.0.join("kernels.ptx");
        fs::write(&dest, REAL).unwrap();
        configure_cuda(CudaBuildMode::Auto, None, &dest).unwrap();
        assert_eq!(fs::read_to_string(&dest).unwrap(), DUMMY);
        assert!(!is_real_ptx(&dest));
    }

    #[test]
    fn explicit_off_never_invokes_configured_nvcc() {
        let _guard = lock_compiler_fixture();
        let directory = TestDirectory::new();
        let dest = directory.0.join("kernels.ptx");
        let marker = directory.0.join("invoked");
        let nvcc = compiler(&directory.0);
        fs::write(directory.0.join("source"), REAL).unwrap();
        configure_cuda(CudaBuildMode::Required, Some(&nvcc), &dest).unwrap();
        assert!(marker.is_file());
        assert_eq!(fs::read_to_string(&dest).unwrap(), REAL);
        fs::remove_file(&marker).unwrap();
        configure_cuda(CudaBuildMode::Off, Some(&nvcc), &dest).unwrap();
        assert!(!marker.exists());
        assert_eq!(fs::read_to_string(dest).unwrap(), DUMMY);
    }

    #[test]
    fn compiler_success_without_output_cannot_reuse_stale_ptx() {
        let _guard = lock_compiler_fixture();
        let directory = TestDirectory::new();
        let dest = directory.0.join("kernels.ptx");
        let nvcc = compiler(&directory.0);
        fs::write(&dest, REAL).unwrap();
        let error = configure_cuda(CudaBuildMode::Required, Some(&nvcc), &dest).unwrap_err();
        assert!(error.contains("nvcc reported success"), "{error}");
        assert!(!dest.exists());
        let marker = directory.0.join("invoked");
        fs::remove_file(&marker).unwrap();
        fs::write(&dest, REAL).unwrap();
        configure_cuda(CudaBuildMode::Auto, Some(&nvcc), &dest).unwrap();
        assert!(marker.is_file());
        assert_eq!(fs::read_to_string(dest).unwrap(), DUMMY);
    }

    #[test]
    fn cuda_build_mode_has_explicit_policy_and_strict_test_precedence() {
        for (value, expected) in [
            (None, CudaBuildMode::Auto),
            (Some("off"), CudaBuildMode::Off),
            (Some("AUTO"), CudaBuildMode::Auto),
            (Some(" required "), CudaBuildMode::Required),
        ] {
            assert_eq!(cuda_build_mode(value, false).unwrap(), expected);
            assert_eq!(
                cuda_build_mode(value, true).unwrap(),
                CudaBuildMode::Required
            );
        }
        for value in ["", "maybe"] {
            let error = cuda_build_mode(Some(value), false).unwrap_err();
            assert!(error.contains("expected off, auto, or required"), "{error}");
        }
    }

    #[test]
    fn strict_cuda_build_rejects_missing_nvcc() {
        let _guard = lock_compiler_fixture();
        let directory = TestDirectory::new();
        let dest = directory.0.join("kernels.ptx");
        let absent = directory.0.join("missing-nvcc");
        for (compiler, expected) in [
            (None, "compiler not found"),
            (Some(absent.as_path()), "failed to invoke nvcc"),
        ] {
            let error = configure_cuda(CudaBuildMode::Required, compiler, &dest).unwrap_err();
            assert!(error.contains("CUDA support is required"), "{error}");
            assert!(error.contains(expected), "{error}");
            assert!(!dest.exists());
        }
    }

    #[test]
    fn real_ptx_requires_nvcc_output_markers() {
        let directory = TestDirectory::new();
        let dest = directory.0.join("kernels.ptx");
        fs::write(&dest, REAL).unwrap();
        assert!(is_real_ptx(&dest));
        for marker in [".version", ".target", ".address_size", ".visible .entry"] {
            fs::write(&dest, REAL.replace(marker, "")).unwrap();
            assert!(!is_real_ptx(&dest), "accepted PTX without {marker}");
        }
    }

    #[test]
    fn generated_raman_limits_agree_in_both_languages() {
        let directory = TestDirectory::new();
        write_cuda_raman_limits(&directory.0).unwrap();
        let read = |name: &str| fs::read_to_string(directory.0.join(name)).unwrap();
        assert_eq!(
            read("cuda_raman_limits.h"),
            "#define AMALTHEA_CUDA_RAMAN_MAX_OSCILLATORS 64\n"
        );
        assert_eq!(
            read("cuda_raman_limits.rs"),
            "pub const CUDA_RAMAN_MAX_OSCILLATORS: usize = 64;\n"
        );
    }
}
