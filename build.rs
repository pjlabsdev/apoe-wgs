// APOE_WGS_COMMIT for the run log and --version: from the environment (release builds) or git
fn main() {
    println!("cargo:rerun-if-env-changed=APOE_WGS_COMMIT");
    println!("cargo:rerun-if-changed=.git/HEAD");
    // changes with every commit, also on the same branch
    println!("cargo:rerun-if-changed=.git/logs/HEAD");
    if std::env::var("APOE_WGS_COMMIT").is_err() {
        if let Ok(o) = std::process::Command::new("git").args(["rev-parse", "--short", "HEAD"]).output() {
            let c = String::from_utf8_lossy(&o.stdout).trim().to_string();
            if o.status.success() && !c.is_empty() {
                println!("cargo:rustc-env=APOE_WGS_COMMIT={c}");
            }
        }
    }
}
