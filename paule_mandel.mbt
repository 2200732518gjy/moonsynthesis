///|
/// Bracket and bisect Q(tau²)=k-1. Relative stopping avoids false zero roots.
/// The monotone equation is solved from fresh inverse-variance weights each time.
pub fn tau_pm(studies : Array[Study]) -> Double raise SynthesisError {
  let p = fixed(studies)
  let target = (studies.length() - 1).to_double()
  if p.residual_q <= target {
    return 0.0
  }
  let mut high = studies[0].variance
  for s in studies {
    high = high.min(s.variance)
  }
  // A huge variance on one uninformative study must not set root resolution.
  let mut low = 0.0
  let mut bracketed = false
  for _ in 0..<2100 {
    let (fit, _, _) = pooled_centered(studies, high)
    if fit.residual_q <= target {
      bracketed = true
      break
    }
    low = high
    high = high * 2.0
    require_finite(high, "PM bracket")
  }
  if !bracketed {
    raise Invalid("PM root could not be bracketed")
  }
  for _ in 0..<160 {
    let mid = low + (high - low) / 2.0
    if mid == low || mid == high {
      break
    }
    let (fit, _, _) = pooled_centered(studies, mid)
    if fit.residual_q > target {
      low = mid
    } else {
      high = mid
    }
  }
  let tau = low + (high - low) / 2.0
  require_finite(tau, "PM tau2")
  let (solution, _, _) = pooled_centered(studies, tau)
  if tau <= 0.0 || (solution.residual_q - target).abs() > 1.0e-10 * target {
    raise Invalid("PM root failed the residual check")
  }
  tau
}

///|
pub fn random_pm(studies : Array[Study]) -> Pool raise SynthesisError {
  pool_at(studies, tau_pm(studies))
}
