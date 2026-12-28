// =============================================================================
// File:            build.rs
// Purpose:         Zero-dependency Cargo build script that compiles the Windows
//                  resource script (assets/app.rc) and links Prism_2rays_3D.ico
//                  plus VERSIONINFO metadata into Semiprime Factorizer.exe.
// Structure:       1. Target OS and toolchain environment inspection.
//                  2. Automatic discovery of Windows SDK `rc.exe` (PATH and
//                     Windows Kits 10 folders) or GNU `windres` fallback.
//                  3. Resource compilation and linker flag emission.
// Required Inputs: assets/app.rc, assets/Prism_2rays_3D.ico, and Windows SDK
//                  rc.exe (or MinGW windres) during Windows target builds.
// Final Output:    Compiled binary resource file in OUT_DIR linked directly
//                  into the executable binary (cleanly skipped on non-Windows).
// =============================================================================

use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

/// Searches PATH and standard Windows Kits 10 SDK folders for `rc.exe`.
fn find_rc_exe() -> Option<PathBuf> {
    if Command::new("rc.exe").arg("/?").output().is_ok() {
        return Some(PathBuf::from("rc.exe"));
    }

    let kits_bases = [
        r"C:\Program Files (x86)\Windows Kits\10\bin",
        r"C:\Program Files\Windows Kits\10\bin",
    ];
    let arch_dir = match env::var("CARGO_CFG_TARGET_ARCH").as_deref() {
        Ok("x86") => "x86",
        Ok("aarch64") => "arm64",
        _ => "x64",
    };

    let mut candidates: Vec<PathBuf> = Vec::new();
    for base in &kits_bases {
        let base_path = Path::new(base);
        if let Ok(entries) = fs::read_dir(base_path) {
            for entry in entries.flatten() {
                let path = entry.path().join(arch_dir).join("rc.exe");
                if path.is_file() {
                    candidates.push(path);
                }
            }
        }
        let direct = base_path.join(arch_dir).join("rc.exe");
        if direct.is_file() {
            candidates.push(direct);
        }
    }

    candidates.sort();
    candidates.pop()
}

/// Locates GNU `windres` for MinGW/GNU Windows toolchains.
fn find_windres() -> Option<PathBuf> {
    for candidate in &["windres.exe", "windres", "x86_64-w64-mingw32-windres"] {
        if Command::new(candidate).arg("--version").output().is_ok() {
            return Some(PathBuf::from(candidate));
        }
    }
    None
}

fn main() {
    println!("cargo:rerun-if-changed=assets/app.rc");
    println!("cargo:rerun-if-changed=assets/Prism_2rays_3D.ico");

    if env::var("CARGO_CFG_TARGET_OS").as_deref() != Ok("windows") {
        return;
    }

    let manifest_dir = PathBuf::from(
        env::var("CARGO_MANIFEST_DIR").expect("CARGO_MANIFEST_DIR environment variable missing"),
    );
    let out_dir = PathBuf::from(
        env::var("OUT_DIR").expect("OUT_DIR environment variable missing"),
    );
    let assets_dir = manifest_dir.join("assets");
    let rc_file = assets_dir.join("app.rc");

    assert!(
        rc_file.is_file(),
        "Windows resource script not found at {}",
        rc_file.display()
    );

    let target_env = env::var("CARGO_CFG_TARGET_ENV").unwrap_or_default();

    if target_env == "msvc" {
        let rc_exe = find_rc_exe().expect(
            "Unable to locate Windows SDK rc.exe. Activate MSVC Developer Environment \
             (or ilammy/msvc-dev-cmd on GitHub Actions).",
        );
        let res_out = out_dir.join("semiprime_factorizer.res");

        let status = Command::new(&rc_exe)
            .arg("/nologo")
            .arg("/i")
            .arg(&assets_dir)
            .arg("/fo")
            .arg(&res_out)
            .arg(&rc_file)
            .status()
            .expect("Failed to launch rc.exe");

        assert!(
            status.success(),
            "rc.exe failed compiling {} (exit status: {})",
            rc_file.display(),
            status
        );

        println!("cargo:rustc-link-arg-bins={}", res_out.display());
    } else if target_env == "gnu" {
        let windres = find_windres().expect("Unable to locate GNU windres executable.");
        let obj_out = out_dir.join("semiprime_factorizer_res.o");

        let status = Command::new(&windres)
            .arg("-I")
            .arg(&assets_dir)
            .arg("-i")
            .arg(&rc_file)
            .arg("-o")
            .arg(&obj_out)
            .status()
            .expect("Failed to launch windres");

        assert!(
            status.success(),
            "windres failed compiling {} (exit status: {})",
            rc_file.display(),
            status
        );

        println!("cargo:rustc-link-arg-bins={}", obj_out.display());
    }
}
