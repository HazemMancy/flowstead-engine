//! Compensated summation.

/// Sum of `xs` by Neumaier's improvement of Kahan summation (Neumaier, Z. Angew. Math. Mech. 54 (1974) 39-51).
/// The result is correct to about one rounding of the exact sum for any order of the terms, so sums used in
/// convergence tests do not depend on accumulated rounding. The order of evaluation is fixed (left to right).
pub fn sum(xs: &[f64]) -> f64 {
    let mut s = 0.0_f64;
    let mut c = 0.0_f64;
    for &x in xs {
        let t = s + x;
        if s.abs() >= x.abs() {
            c += (s - t) + x;
        } else {
            c += (x - t) + s;
        }
        s = t;
    }
    s + c
}

#[cfg(test)]
#[allow(clippy::float_cmp, reason = "tests compare exact and pinned values on purpose")]
mod tests {
    use super::sum;

    #[test]
    fn empty_and_simple() {
        assert_eq!(sum(&[]), 0.0);
        assert_eq!(sum(&[1.0, 2.0, 3.5]), 6.5);
    }

    #[test]
    fn cancellation() {
        // Naive left-to-right summation gives 0 here; the exact sum is 2.
        assert_eq!(sum(&[1.0, 1e100, 1.0, -1e100]), 2.0);
        // Mole fractions that should sum to one.
        let x = [0.1_f64; 10];
        assert_eq!(sum(&x), 1.0);
    }
}
