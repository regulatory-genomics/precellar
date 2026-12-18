use std::env;
use std::fs;
use std::path::Path;

fn main() {
    let manifest_dir = env::var("CARGO_MANIFEST_DIR").unwrap();
    let templates_dir = Path::new(&manifest_dir).join("seqspec_templates");
    println!("cargo:rerun-if-changed={}", templates_dir.display());

    let mut entries: Vec<(String, String)> = Vec::new();
    if templates_dir.exists() {
        for entry in fs::read_dir(&templates_dir).expect("failed to read seqspec_templates") {
            let path = entry.unwrap().path();
            if path.extension().and_then(|s| s.to_str()) == Some("yaml") {
                println!("cargo:rerun-if-changed={}", path.display());
                let stem = path
                    .file_stem()
                    .and_then(|s| s.to_str())
                    .expect("invalid template filename")
                    .to_string();
                let abs = fs::canonicalize(&path).unwrap();
                entries.push((stem, abs.to_string_lossy().into_owned()));
            }
        }
    }
    entries.sort_by(|a, b| a.0.cmp(&b.0));

    let mut code = String::from("pub static SEQSPEC_TEMPLATES: &[(&str, &str)] = &[\n");
    for (name, path) in entries {
        code.push_str(&format!("    ({:?}, include_str!({:?})),\n", name, path));
    }
    code.push_str("];\n");

    let out_dir = env::var("OUT_DIR").unwrap();
    fs::write(Path::new(&out_dir).join("seqspec_templates.rs"), code)
        .expect("failed to write seqspec_templates.rs");
}
