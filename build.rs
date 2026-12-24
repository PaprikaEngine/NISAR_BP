//! Provides the SPIR-V of `shaders/backproject.comp` in `OUT_DIR`.
//!
//! The compiled shaders are checked in, with a hash of what they were compiled
//! from. While that hash matches, building needs no shader compiler. After an edit
//! to the shader (or to the options below) this runs `glslc`. To refresh the
//! checked-in files, build once with `NISAR_BP_UPDATE_SHADERS=1`.

use std::{env, error::Error, fs, path::PathBuf, process::Command};

const SOURCE: &str = "shaders/backproject.comp";
const HASH: &str = "shaders/backproject.hash";
/// Output file and additional compiler options.
const VARIANTS: [(&str, &[&str]); 2] = [
    ("backproject_f32.spv", &[]),
    ("backproject_f64.spv", &["-DUSE_F64"]),
];
const OPTIONS: [&str; 3] = ["--target-env=vulkan1.1", "-O", "-Werror"];

fn main() -> Result<(), Box<dyn Error>> {
    println!("cargo::rerun-if-changed=build.rs");
    println!("cargo::rerun-if-changed=shaders");
    for name in ["GLSLC", "VULKAN_SDK", "NISAR_BP_UPDATE_SHADERS"] {
        println!("cargo::rerun-if-env-changed={name}");
    }
    let out = PathBuf::from(env::var("OUT_DIR")?);
    let hash = format!("{:016x}\n", source_hash()?);
    let update = env::var_os("NISAR_BP_UPDATE_SHADERS").is_some_and(|v| v == "1");
    // Trimmed, as git may have converted the line ending.
    let current = fs::read_to_string(HASH).is_ok_and(|h| h.trim() == hash.trim());

    if current && !update {
        for (name, _) in VARIANTS {
            fs::copy(format!("shaders/{name}"), out.join(name))?;
        }
    } else {
        for (name, options) in VARIANTS {
            compile(options, &out.join(name))?;
            if update {
                fs::copy(out.join(name), format!("shaders/{name}"))?;
            }
        }
        if update {
            fs::write(HASH, &hash)?;
        } else {
            println!(
                "cargo::warning=the checked-in SPIR-V is out of date; build with \
                 NISAR_BP_UPDATE_SHADERS=1 to refresh it"
            );
        }
    }
    println!(
        "cargo::rustc-env=NISAR_BP_SHADERS_CURRENT={}",
        current || update
    );
    Ok(())
}

/// FNV-1a over the source, ignoring carriage returns, and the options.
fn source_hash() -> Result<u64, Box<dyn Error>> {
    let mut input = fs::read(SOURCE)?;
    input.retain(|&b| b != b'\r');
    input.extend_from_slice(format!("{OPTIONS:?}{VARIANTS:?}").as_bytes());
    Ok(input.iter().fold(0xcbf2_9ce4_8422_2325, |hash, &byte| {
        (hash ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3)
    }))
}

fn compile(options: &[&str], output: &PathBuf) -> Result<(), Box<dyn Error>> {
    let glslc = glslc();
    let status = Command::new(&glslc)
        .args(OPTIONS)
        .args(options)
        .arg(SOURCE)
        .arg("-o")
        .arg(output)
        .status()
        .map_err(|e| {
            format!(
                "{SOURCE} differs from the checked-in SPIR-V and has to be compiled, but \
                 `{}` could not be run ({e}). Install glslc (Vulkan SDK; `glslc` on Fedora \
                 and Debian; `shaderc` in Homebrew) or set GLSLC to its path.",
                glslc.display()
            )
        })?;
    if !status.success() {
        return Err(format!("glslc failed on {SOURCE} ({status})").into());
    }
    Ok(())
}

/// `$GLSLC`, else the one of the Vulkan SDK, else whatever is on the path.
fn glslc() -> PathBuf {
    if let Some(path) = env::var_os("GLSLC") {
        return path.into();
    }
    let name = format!("glslc{}", env::consts::EXE_SUFFIX);
    env::var_os("VULKAN_SDK")
        .into_iter()
        .flat_map(|sdk| ["bin", "Bin"].map(|dir| PathBuf::from(&sdk).join(dir).join(&name)))
        .find(|path| path.is_file())
        .unwrap_or_else(|| name.into())
}
