//! Finding a dependency's exact version in `Cargo.lock`.

/// The string value of `key` in one `[[package]]` block.
fn field<'a>(block: &'a str, key: &str) -> Option<&'a str> {
    let start = format!("{key} = \"");
    block
        .lines()
        .find_map(|l| l.strip_prefix(start.as_str())?.strip_suffix('"'))
}

/// The locked version of the checked package `name`: its only version or,
/// where another crate brings in a second one (anofox-statistics uses statrs
/// 0.18.0), the one that the `check-*` crates themselves depend on. `None` if
/// the package is absent or that leaves no single version.
///
/// With several versions Cargo writes a dependency as `"name version"`.
#[must_use]
pub fn locked_version(lock: &str, name: &str) -> Option<String> {
    let packages = || lock.split("[[package]]\n");
    let locked: Vec<&str> = packages()
        .filter(|p| field(p, "name") == Some(name))
        .filter_map(|p| field(p, "version"))
        .collect();
    if let [only] = locked[..] {
        return Some(only.to_string());
    }
    let start = format!("\"{name} ");
    let mut used: Vec<&str> = packages()
        .filter(|p| field(p, "name").is_some_and(|n| n.starts_with("check-")))
        .flat_map(str::lines)
        .filter_map(|l| {
            l.trim()
                .strip_prefix(start.as_str())?
                .split(['"', ' '])
                .next()
        })
        .collect();
    used.sort_unstable();
    used.dedup();
    if let [only] = used[..] {
        return Some(only.to_string());
    }
    None
}

#[cfg(test)]
mod tests {
    use super::locked_version;

    const LOCK: &str = "[[package]]\nname = \"puruspe\"\nversion = \"0.4.4\"\n\n[[package]]\nname = \"dup\"\nversion = \"1.0.0\"\n\n[[package]]\nname = \"dup\"\nversion = \"2.0.0\"\n\n[[package]]\nname = \"broken\"\nsource = \"x\"\n";

    fn package(name: &str, dependency: &str) -> String {
        format!(
            "\n[[package]]\nname = \"{name}\"\nversion = \"0.1.0\"\ndependencies = [\n \"{dependency}\",\n]\n"
        )
    }

    #[test]
    fn finds_single_versions() {
        assert_eq!(locked_version(LOCK, "puruspe").as_deref(), Some("0.4.4"));
        assert_eq!(locked_version(LOCK, "dup"), None);
        assert_eq!(locked_version(LOCK, "absent"), None);
        assert_eq!(locked_version(LOCK, "broken"), None);
        assert_eq!(locked_version("name = \"x\"", "x"), None);
    }

    /// Two versions of a package: the check crates' own dependency decides,
    /// not another crate's, and two check crates must agree.
    #[test]
    fn the_check_crates_choose_between_two_versions() {
        let other = LOCK.to_string() + &package("other", "dup 1.0.0");
        assert_eq!(locked_version(&other, "dup"), None);
        let one = other + &package("check-dup", "dup 2.0.0");
        assert_eq!(locked_version(&one, "dup").as_deref(), Some("2.0.0"));
        let agree = one + &package("check-dup-fix", "dup 2.0.0 (registry+x)");
        assert_eq!(locked_version(&agree, "dup").as_deref(), Some("2.0.0"));
        let differ = agree + &package("check-more", "dup 1.0.0");
        assert_eq!(locked_version(&differ, "dup"), None);
        assert_eq!(locked_version(&differ, "puruspe").as_deref(), Some("0.4.4"));
    }
}
