use harness::{Check, Outcome, Point, finish};

/// A whole number stored as a double, as the crate's integer argument.
fn whole(p: &Point, name: &str) -> u64 {
    let v = p.scalar(name);
    assert!(
        v.fract() == 0.0 && (0.0..=9_007_199_254_740_992.0).contains(&v),
        "{name} = {v} is not a whole number up to 2^53"
    );
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "v is a whole number from 0 to 2^53 (asserted above)"
    )]
    let v = v as u64;
    v
}

/// An integer as the `comb` dataset stores it: its high and low 32 bits.
fn limbs(c: u64) -> Outcome {
    let part = |v: u64| f64::from(u32::try_from(v & 0xFFFF_FFFF).expect("32 bits"));
    Outcome::Value(vec![vec![part(c >> 32), part(c)]])
}

#[test]
fn num_integer_matches_reference() {
    let results = [Check {
        function: "num_integer::binomial",
        dataset: "comb",
        expected: &[],
    }
    .run(|p| limbs(num_integer::binomial(whole(p, "n"), whole(p, "k"))))];
    finish("num-integer", &results);
}
