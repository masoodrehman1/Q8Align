//! Generalized weighted lower bound for an RGEA exact-seed bridge.
//!
//! Let `a` be the score-loss cost of a substitution, `b` the cost of a
//! query-consuming gap/deletion event, and `c` the cost of a target-consuming
//! gap/insertion event. All costs must be positive integer units and gaps must
//! be linear per character.
//!
//! For `m` skipped query-anchored blocks and signed diagonal displacement
//! `delta`, this returns the exact integer minimum of the relaxed constraints
//!
//!   X + D + I >= m,  I - D = delta,
//!
//! with loss `a*X + b*D + c*I`.
//!
//! This function is a lower bound on the loss of any realizable bridge. It is
//! not a complete local-alignment certificate by itself; prefix, suffix and
//! all-block-destruction terms are separate proof obligations.

/// Exact weighted bridge lower bound, computed with checked i128 intermediates.
///
/// Parameters:
/// - `m`: number of complete query blocks strictly between the two anchors;
/// - `delta`: signed change in diagonal (target displacement minus query shift);
/// - `a`: score loss for a substitution;
/// - `b`: score loss for one query-consuming gap/deletion base;
/// - `c`: score loss for one target-consuming gap/insertion base.
///
/// Returns an error for non-positive weights or if the result does not fit i64.
pub fn weighted_bridge_loss_lower_bound(
    m: usize,
    delta: i64,
    a: i64,
    b: i64,
    c: i64,
) -> Result<i64, String> {
    if a <= 0 || b <= 0 || c <= 0 {
        return Err("bridge weights a, b and c must all be positive".to_string());
    }

    let m128 = i128::try_from(m)
        .map_err(|_| "query-block count does not fit i128".to_string())?;
    let d128 = delta as i128;
    let a128 = a as i128;
    let b128 = b as i128;
    let c128 = c as i128;
    let q = b128.checked_add(c128)
        .ok_or_else(|| "b+c overflowed i128".to_string())?;
    let two_a = a128.checked_mul(2)
        .ok_or_else(|| "2*a overflowed i128".to_string())?;

    let abs_delta = d128.abs();
    let residual = (m128 - abs_delta).max(0);
    let phi = if q >= two_a {
        a128.checked_mul(residual)
            .ok_or_else(|| "substitution residual cost overflowed i128".to_string())?
    } else {
        let paired = (residual / 2).checked_mul(q)
            .ok_or_else(|| "paired-indel residual cost overflowed i128".to_string())?;
        let odd = if residual % 2 == 0 { 0 } else { a128.min(q) };
        paired.checked_add(odd)
            .ok_or_else(|| "residual bridge cost overflowed i128".to_string())?
    };

    let drift = if d128 >= 0 {
        c128.checked_mul(d128)
            .ok_or_else(|| "positive-drift cost overflowed i128".to_string())?
    } else {
        b128.checked_mul(-d128)
            .ok_or_else(|| "negative-drift cost overflowed i128".to_string())?
    };
    let total = drift.checked_add(phi)
        .ok_or_else(|| "total bridge cost overflowed i128".to_string())?;
    i64::try_from(total).map_err(|_| "bridge cost does not fit i64".to_string())
}

#[cfg(test)]
mod tests {
    use super::weighted_bridge_loss_lower_bound;

    fn brute_force(m: usize, delta: i64, a: i64, b: i64, c: i64) -> i64 {
        let mut best = i64::MAX;
        // For the finite audit ranges below, an optimum is guaranteed to lie
        // inside this deliberately generous box. This is a test oracle only.
        for x in 0..=48i64 {
            for d in 0..=48i64 {
                for i in 0..=48i64 {
                    if x + d + i >= m as i64 && i - d == delta {
                        best = best.min(a*x + b*d + c*i);
                    }
                }
            }
        }
        assert_ne!(best, i64::MAX, "brute-force box missed optimum");
        best
    }

    #[test]
    fn closed_form_matches_direct_integer_optimization_six_models() {
        let models = [
            (5, 6, 4),  // RGEA +2/-3/-4
            (4, 3, 2),  // q < 2a
            (5, 2, 3),  // q < 2a
            (3, 4, 4),  // q > 2a
            (7, 9, 5),  // q = 2a
            (2, 6, 1),  // strongly asymmetric insertion/deletion costs
        ];
        let mut checks = 0usize;
        for (a,b,c) in models {
            for m in 0..=10usize {
                for delta in -10i64..=10 {
                    let formula = weighted_bridge_loss_lower_bound(m, delta, a,b,c).unwrap();
                    let oracle = brute_force(m, delta, a,b,c);
                    assert_eq!(formula, oracle,
                        "model=({a},{b},{c}) m={m} delta={delta}");
                    checks += 1;
                }
            }
        }
        assert_eq!(checks, 6 * 11 * 21);
    }

    #[test]
    fn rejects_non_positive_weights() {
        assert!(weighted_bridge_loss_lower_bound(1, 0, 0, 1, 1).is_err());
        assert!(weighted_bridge_loss_lower_bound(1, 0, 1, -1, 1).is_err());
    }

    #[test]
    fn current_weights_dominate_four_times_unit_exact_seed_gcs_h() {
        for m in 0..=100usize {
            for delta in -400i64..=400 {
                let gamma = weighted_bridge_loss_lower_bound(m, delta, 5,6,4).unwrap();
                let rhs = 4 * (m as i64).max(delta.abs());
                assert!(gamma >= rhs, "m={m} delta={delta} gamma={gamma} rhs={rhs}");
            }
        }
    }
}
