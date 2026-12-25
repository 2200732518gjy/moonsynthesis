///|
/// Point estimates, uncertainty and normalized weights; no mutable state escapes.
pub struct Pool {
  estimate : Double
  variance : Double
  // Legacy field is a snapshot; mutation must not affect methods or JSON.
  weights : Array[Double]
  priv fitted_weights : Array[Double]
  tau2 : Double
  residual_q : Double
}

///|
pub impl ToJson for Pool with fn to_json(self) {
  let fields : Map[String, Json] = {
    "estimate": Json(self.estimate),
    "variance": Json(self.variance),
    "weights": Json(self.fitted_weights),
    "tau2": Json(self.tau2),
    "residual_q": Json(self.residual_q),
  }
  Json(fields)
}

///|
pub extend Pool with ToJson::{to_json}

///|
pub fn Pool::estimate(self : Pool) -> Double {
  self.estimate
}

///|
pub fn Pool::variance(self : Pool) -> Double {
  self.variance
}

///|
pub fn Pool::weights(self : Pool) -> Array[Double] {
  self.fitted_weights.copy()
}

///|
pub fn Pool::tau2(self : Pool) -> Double {
  self.tau2
}

///|
pub fn Pool::residual_q(self : Pool) -> Double {
  self.residual_q
}

///|
/// Scale weights by the smallest total variance to avoid overflow in 1/v.
pub fn pool_at(
  studies : Array[Study],
  tau2 : Double,
) -> Pool raise SynthesisError {
  validate_studies(studies, 2)
  require_finite(tau2, "tau2")
  if tau2 < 0.0 {
    raise Invalid("tau2 must be nonnegative")
  }
  let (pool, _, _) = pooled_centered(studies, tau2)
  pool
}

///|
/// Neumaier summation also retains the small term when a larger one follows.
fn accurate_sum(values : Array[Double]) -> Double {
  let (sum, correction) = sum_parts(values)
  sum + correction
}

///|
fn sum_parts(values : Array[Double]) -> (Double, Double) {
  let mut sum = 0.0
  let mut correction = 0.0
  for a in values {
    let next = sum + a
    let error = if sum.abs() >= a.abs() {
      sum - next + a
    } else {
      a - next + sum
    }
    correction = correction + error
    sum = next
  }
  (sum, correction)
}

///|
/// Split a binary64 mantissa into two short components without multiplying
/// a large argument by a splitter. Do not round the top binade to infinity.
fn product_high(x : Double) -> Double {
  let bits = x.reinterpret_as_uint64()
  let rounded = if x.abs() > 1.7976931e308 { bits } else { bits + 0x4000000UL }
  (rounded & 0xfffffffff8000000UL).reinterpret_as_double()
}

///|
/// Recover the low part of a rounded product (Dekker split, no FMA required).
fn product_tail(a : Double, b : Double, ab : Double) -> Double {
  let ah = product_high(a)
  let bh = product_high(b)
  let al = a - ah
  let bl = b - bh
  ah * bh - ab + ah * bl + al * bh + al * bl
}

///|
/// A rounded reciprocal can change the sign of a nearly cancelled numerator.
/// Keep the division remainder as well as the low part of w * effect.
fn weighted_offset(
  studies : Array[Study],
  weights : Array[Double],
  origin : Double,
  scale : Double,
  tau2 : Double,
) -> Double {
  let terms : Array[Double] = []
  for i in 0..<studies.length() {
    let x = studies[i].effect - origin
    let w = weights[i]
    let total = studies[i].variance + tau2
    let term = w * x
    terms.push(term)
    if w != 1.0 && x != 0.0 {
      let back = w * total
      let remainder = scale - back - product_tail(w, total, back)
      terms.push(product_tail(w, x, term) + remainder / total * x)
    }
  }
  accurate_sum(terms)
}

///|
/// Select the most precise study, breaking ties by effect, not input order.
/// Only shift tightly concentrated data: otherwise mixed-sign cancellation
/// is better handled in the original coordinates by compensated summation.
fn effect_origin(studies : Array[Study], weights : Array[Double]) -> Double {
  let mut anchor = 0
  for i in 1..<studies.length() {
    if weights[i] > weights[anchor] ||
      (
        weights[i] == weights[anchor] &&
        studies[i].effect < studies[anchor].effect
      ) {
      anchor = i
    }
  }
  let base = studies[anchor].effect
  let deviations = Array::makei(studies.length(), i => {
    (studies[i].effect - base).abs() * weights[i]
  })
  if accurate_sum(deviations) / accurate_sum(weights) <= base.abs() / 2.0 {
    base
  } else {
    0.0
  }
}

///|
/// For validated data only. Keep the mean in two parts for Q and diagnostics:
/// rounding the absolute mean can discard a whole residual at large offsets.
fn pooled_centered(
  studies : Array[Study],
  tau2 : Double,
) -> (Pool, Double, Double) raise SynthesisError {
  let mut scale = studies[0].variance + tau2
  require_finite(scale, "total variance")
  for s in studies {
    scale = scale.min(s.variance + tau2)
  }
  let weights : Array[Double] = []
  for s in studies {
    let total = s.variance + tau2
    require_finite(total, "total variance")
    let w = scale / total
    weights.push(w)
  }
  let origin = effect_origin(studies, weights)
  let sum = accurate_sum(weights)
  let offset = weighted_offset(studies, weights, origin, scale, tau2) / sum
  let estimate = origin + offset
  let variance = scale / sum
  require_finite(estimate, "pooled estimate")
  if variance <= 0.0 {
    raise Invalid("pooled variance underflow")
  }
  require_finite(variance, "pooled variance")
  let squares : Array[Double] = []
  for i in 0..<studies.length() {
    weights[i] = weights[i] / sum
    if weights[i] <= 0.0 {
      raise Invalid("normalized weight underflow")
    }
    let residual = (studies[i].effect - origin - offset) /
      (studies[i].variance + tau2).sqrt()
    squares.push(residual * residual)
  }
  let q = accurate_sum(squares)
  require_finite(q, "residual Q")
  let pool : Pool = {
    estimate,
    variance,
    weights: weights.copy(),
    fitted_weights: weights,
    tau2,
    residual_q: q,
  }
  (pool, origin, offset)
}

///|
/// Fixed effect inference assumes one shared true effect.
pub fn fixed(studies : Array[Study]) -> Pool raise SynthesisError {
  pool_at(studies, 0.0)
}
