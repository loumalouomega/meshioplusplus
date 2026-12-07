use std::env;
use std::path::{Path, PathBuf};

fn find_lib_dir(prefix: &Path) -> Option<PathBuf> {
    for sub in ["lib", "lib64", "bin"] {
        let candidate = prefix.join(sub);
        if candidate.is_dir() {
            return Some(candidate);
        }
    }
    None
}

fn locate_meshioplusplus() -> (PathBuf, PathBuf) {
    #[cfg(feature = "vendored")]
    {
        let manifest_dir = PathBuf::from(env::var("CARGO_MANIFEST_DIR").unwrap());
        let repo_root = manifest_dir
            .parent()
            .and_then(|p| p.parent())
            .and_then(|p| p.parent())
            .expect("meshioplusplus-sys vendored feature expects to live inside the repository")
            .to_path_buf();
        let dst = cmake::Config::new(&repo_root)
            .define("MESHIOPLUSPLUS_BUILD_PYTHON", "OFF")
            .define("MESHIOPLUSPLUS_BUILD_C_API", "ON")
            .define("MESHIOPLUSPLUS_WITH_HDF5", "OFF")
            .define("MESHIOPLUSPLUS_WITH_NETCDF", "OFF")
            .define("MESHIOPLUSPLUS_WITH_OCCT", "OFF")
            .build();
        let include = dst.join("include");
        let lib = find_lib_dir(&dst).unwrap_or_else(|| dst.join("lib"));
        println!("cargo:rustc-link-search=native={}", lib.display());
        println!("cargo:rustc-link-lib=dylib=meshioplusplus");
        return (include, lib);
    }

    #[cfg(not(feature = "vendored"))]
    {
        for var in ["MESHIOPLUSPLUS_DIR", "MESHIOPLUSPLUS_HOME"] {
            println!("cargo:rerun-if-env-changed={var}");
            if let Ok(dir) = env::var(var) {
                let prefix = PathBuf::from(&dir);
                let include = prefix.join("include");
                let header = include.join("meshioplusplus").join("meshioplusplus.h");
                if header.is_file() {
                    let lib = find_lib_dir(&prefix).unwrap_or_else(|| prefix.join("lib"));
                    println!("cargo:rustc-link-search=native={}", lib.display());
                    println!("cargo:rustc-link-lib=dylib=meshioplusplus");
                    return (include, lib);
                }
                panic!(
                    "meshioplusplus-sys: {var} is set to '{}' but '{}' was not found. \
                     Build and install the C API with `build/configure.sh --c-api` and install into that prefix.",
                    dir,
                    header.display()
                );
            }
        }

        if let Ok(lib) = pkg_config::Config::new()
            .atleast_version("1.0.0")
            .probe("meshioplusplus")
        {
            if let Some(inc) = lib.include_paths.first() {
                let lib_dir = lib
                    .link_paths
                    .first()
                    .cloned()
                    .unwrap_or_else(|| inc.parent().unwrap_or(inc).join("lib"));
                return (inc.clone(), lib_dir);
            }
        }

        panic!(
            "meshioplusplus-sys: could not locate libmeshioplusplus via MESHIOPLUSPLUS_DIR, \
             MESHIOPLUSPLUS_HOME, or pkg-config (`meshioplusplus.pc`).\n\
             Build and install the C API first:\n  \
             build/configure.sh --c-api --build && cmake --install <build-dir> --prefix <prefix>\n\
             then set MESHIOPLUSPLUS_DIR=<prefix> (or enable the `vendored` feature)."
        );
    }
}

fn main() {
    let (include_dir, _lib_dir) = locate_meshioplusplus();
    let header = include_dir.join("meshioplusplus").join("meshioplusplus.h");
    println!("cargo:rerun-if-changed={}", header.display());

    let mut builder = bindgen::Builder::default()
        .header(header.to_string_lossy())
        .clang_arg(format!("-I{}", include_dir.display()))
        .allowlist_function("mio_.*")
        .allowlist_type("mio_.*")
        .allowlist_var("MIO_.*")
        .default_enum_style(bindgen::EnumVariation::NewType {
            is_bitfield: false,
            is_global: false,
        })
        .derive_debug(true)
        .derive_default(true)
        .parse_callbacks(Box::new(bindgen::CargoCallbacks::new()));

    // On Windows, meshioplusplus.pc does not define MIO_SHARED, which MIO_API
    // needs for __declspec(dllimport).
    if env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows") {
        builder = builder.clang_arg("-DMIO_SHARED");
    }

    let bindings = builder
        .generate()
        .expect("meshioplusplus-sys: bindgen failed to generate bindings for meshioplusplus.h");

    let out_path = PathBuf::from(env::var("OUT_DIR").unwrap());
    bindings
        .write_to_file(out_path.join("bindings.rs"))
        .expect("meshioplusplus-sys: failed to write generated bindings.rs");
}
