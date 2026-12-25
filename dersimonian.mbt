///|
/// DerSimonian-Laird method-of-moments estimate, truncated at zero.
pub fn tau_dl(studies : Array[Study]) -> Double raise SynthesisError {
  let p = fixed(studies)
  let excess = p.residual_q - (studies.length() - 1).to_double()
  if excess <= 0.0 {
    return 0.0
  }
  let mut scale = studies[0].variance
  for s in studies {
    scale = scale.min(s.variance)
  }
  let mut sum = 0.0
  // sum^2 - sum(w^2) = 2 sum_{i<j} w_i w_j, without cancellation.
  let mut pairs = 0.0
  for s in studies {
    let w = scale / s.variance
    pairs = pairs + sum * w
    sum = sum + w
  }
  let denominator = 2.0 * pairs / sum
  if denominator <= 0.0 {
    raise Invalid("effective study weights degenerate")
  }
  let tau = excess * (scale / denominator)
  if tau <= 0.0 {
    raise Invalid("DL variance underflow")
  }
  require_finite(tau, "DL tau2")
  tau
}

///|
pub fn random_dl(studies : Array[Study]) -> Pool raise SynthesisError {
  pool_at(studies, tau_dl(studies))
}
