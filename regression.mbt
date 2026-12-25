///|
/// Coefficient uncertainty uses the chosen normal or conservative modified-HK
/// scale. The covariance matrix below already includes that scale factor.
#derive(ToJson)
pub(all) struct Coefficient {
  name : String
  estimate : Double
  standard_error : Double
  confidence : Interval
}

///|
pub extend Coefficient with ToJson::{to_json}

///|
/// A fitted study-level model with an implicit intercept. Private construction
/// prevents invalid fitted objects from reaching the prediction operation.
pub struct Regression {
  model : Model
  count : Int32
  residual_df : Int32
  tau2 : Double
  residual_q : Double
  residual_heterogeneity_q : Double
  iterations : Int32
  inference : Inference
  alpha : Double
  // Preserve the public 0.2.3 fields as independent snapshots.
  priv fitted_coefficients : Array[Coefficient]
  priv fitted_covariance : Array[Array[Double]]
  coefficients : Array[Coefficient]
  covariance : Array[Array[Double]]
  priv prediction_center : Array[Double]
  priv prediction_scale : Array[Double]
  priv effect_origin : Double
  priv effect_scale : Double
  priv prediction_beta : Array[Double]
  priv prediction_adjustment : Array[Double]
  priv prediction_inverse : Array[Array[Double]]
  priv prediction_factor : Double
}

///|
// Keep the existing public JSON schema: numerical working coordinates are
// private implementation state, not additional protocol fields.
pub impl ToJson for Regression with fn to_json(self) {
  let fields : Map[String, Json] = {
    "model": Json(self.model),
    "count": Json(self.count),
    "residual_df": Json(self.residual_df),
    "tau2": Json(self.tau2),
    "residual_q": Json(self.residual_q),
    "residual_heterogeneity_q": Json(self.residual_heterogeneity_q),
    "iterations": Json(self.iterations),
    "inference": Json(self.inference),
    "alpha": Json(self.alpha),
    "coefficients": Json(self.fitted_coefficients),
    "covariance": Json(self.fitted_covariance),
  }
  Json(fields)
}

///|
pub extend Regression with ToJson::{to_json}

///|
pub fn Regression::tau2(self : Regression) -> Double {
  self.tau2
}

///|
pub fn Regression::coefficients(self : Regression) -> Array[Coefficient] {
  self.fitted_coefficients.copy()
}

///|
pub fn Regression::residual_df(self : Regression) -> Int32 {
  self.residual_df
}

///|
// Low part of a-b when d is its rounded value.
fn difference_tail(a : Double, b : Double, d : Double) -> Double {
  if a.abs() >= b.abs() {
    a - d - b
  } else {
    a - (d + b)
  }
}

///|
/// Standardize once with an order-independent effect origin. The variance
/// estimator is also usable when an absolute confidence interval would round away.
fn scaled_effects(
  studies : Array[Study],
  with_moderators~ : Bool = false,
) -> (Double, Double, Array[Double], Array[Double]) raise SynthesisError {
  let k = studies.length()
  let mut vscale = studies[0].variance
  for s in studies {
    vscale = vscale.min(s.variance)
  }
  let anchor = effect_origin(studies, studies.map(s => vscale / s.variance))
  // A distant anchor may erase the entire dispersion of a second level.
  // Keep the translation only when each centered response is exact. The
  // intercept-only fit uses its own compensated pooling coordinates.
  let origin = if with_moderators &&
    studies.any(s => difference_tail(s.effect, anchor, s.effect - anchor) != 0.0) {
    0.0
  } else {
    anchor
  }
  // Scale by a power of two: dividing by sqrt(min variance) directly
  // can discard the difference of two representable effects before QR.
  // Round down so every scaled variance is >= 1, as the REML bound needs.
  let unit = (vscale.sqrt().reinterpret_as_uint64() & 0x7ff0000000000000UL).reinterpret_as_double()
  let yscale = if unit * unit > vscale { unit / 2.0 } else { unit }
  vscale = yscale * yscale
  let y = Array::makei(k, i => (studies[i].effect - origin) / yscale)
  let v = Array::makei(k, i => studies[i].variance / vscale)
  for i in 0..<k {
    require_finite(y[i], "scaled effect")
    require_finite(v[i], "scaled variance")
  }
  (vscale, origin, y, v)
}

///|
/// Fit independent aggregate effects with 0..8 numeric moderators, always an
/// intercept, k > p and k <= 512. Rows align with study order. Categorical
/// moderators must be explicitly dummy coded with one reference level omitted.
pub fn meta_regression(
  studies : Array[Study],
  moderators : Array[Array[Double]],
  names : Array[String],
  inference~ : Inference = ModifiedHK,
  alpha~ : Double = 0.05,
) -> Regression raise SynthesisError {
  validate_studies(studies, 2)
  require_alpha(alpha)
  let k = studies.length()
  let m = names.length()
  let p = m + 1
  if m > 8 || k <= p || moderators.length() != k {
    raise Invalid(
      "regression requires 0..8 moderators, k > p, and one row per study",
    )
  }
  for j in 0..<m {
    if blank_label(names[j]) ||
      names[j].length() > 128 ||
      names[j] == "intercept" {
      raise Invalid("invalid moderator name")
    }
    for l in 0..<j {
      if names[l] == names[j] {
        raise Invalid("duplicate moderator name")
      }
    }
  }
  for row in moderators {
    if row.length() != m {
      raise Invalid("moderator row width differs from names")
    }
    for a in row {
      require_finite(a, "moderator")
    }
  }
  let center = zeros(m)
  let scale = zeros(m)
  for j in 0..<m {
    let mut lo = moderators[0][j]
    let mut hi = lo
    for row in moderators {
      lo = lo.min(row[j])
      hi = hi.max(row[j])
    }
    center[j] = lo / 2.0 + hi / 2.0
    // As with y, keep the design reversible. In particular, division by
    // a non-binary range can introduce artificial residuals on steep lines.
    if moderators.any(row => {
        difference_tail(row[j], center[j], row[j] - center[j]) != 0.0
      }) {
      center[j] = 0.0
    }
    let range = (hi - center[j]).abs().max((lo - center[j]).abs())
    let unit = (range.reinterpret_as_uint64() & 0x7ff0000000000000UL).reinterpret_as_double()
    scale[j] = if unit == 0.0 { range } else { unit }
    require_finite(scale[j], "moderator range")
    if scale[j] <= 0.0 {
      raise Invalid("constant moderator duplicates intercept")
    }
  }
  let x = Array::makei(k, i => {
    Array::makei(p, j => {
      if j == 0 {
        1.0
      } else {
        (moderators[i][j - 1] - center[j - 1]) / scale[j - 1]
      }
    })
  })
  let (vscale, origin, y, v) = scaled_effects(studies, with_moderators=m > 0)
  let yscale = vscale.sqrt()
  let residual_heterogeneity_q = if m == 0 {
    fixed(studies).residual_q
  } else {
    weighted_qr(x, y, v, 0.0).residual_q
  }
  let (tau, fit, iterations) = solve_reml(x, y, v)
  let tau2 = tau * vscale
  require_finite(tau2, "REML tau2")
  if tau > 0.0 && tau2 == 0.0 {
    raise Invalid("REML variance underflow")
  }
  // With only an intercept, pooling and regression are the same model.
  // Reuse the compensated weights in original units, including for HK.
  let pooled = if m == 0 { Some(pool_at(studies, tau2)) } else { None }
  let residual_q = match pooled {
    Some(pool) => pool.residual_q
    None => fit.residual_q
  }
  let df = k - p
  let factor = match inference {
    Normal => 1.0
    ModifiedHK => (residual_q / df.to_double()).max(1.0)
  }
  let critical = match inference {
    Normal => normal_critical(alpha)
    ModifiedHK => student_critical(alpha, df)
  }
  // Back-transform the centered/scaled design and effect units.
  let transform = Array::makei(p, _ => zeros(p))
  transform[0][0] = yscale
  for j in 1..<p {
    transform[j][j] = yscale / scale[j - 1]
    transform[0][j] = -center[j - 1] * transform[j][j]
  }
  let estimates = zeros(p)
  // Transform the covariance FACTOR, not a dense covariance quadratic form.
  // This also prevents cancellation in the reported intercept uncertainty
  // when the moderators are correlated, even before prediction is requested.
  let coefficient_root = Array::makei(p, _ => zeros(p))
  let covariance = Array::makei(p, _ => zeros(p))
  if pooled is Some(pool) {
    estimates[0] = pool.estimate
    covariance[0][0] = pool.variance * factor
    require_finite(covariance[0][0], "coefficient covariance")
  } else {
    for j in 0..<p {
      estimates[j] = fitted_sum(
        transform[j],
        fit.beta,
        fit.adjustment,
        if j == 0 {
          origin
        } else {
          0.0
        },
      )
      for h in 0..<p {
        coefficient_root[j][h] = accurate_sum(
            Array::makei(p, l => transform[j][l] * fit.inverse[l][h]),
          ) *
          factor.sqrt()
        require_finite(coefficient_root[j][h], "coefficient covariance factor")
      }
      require_finite(estimates[j], "coefficient estimate")
    }
    for j in 0..<p {
      for l in 0..<(j + 1) {
        let mut value = 0.0
        for h in 0..<p {
          value = value + coefficient_root[j][h] * coefficient_root[l][h]
        }
        require_finite(value, "coefficient covariance")
        covariance[j][l] = value
        covariance[l][j] = value
      }
    }
  }
  let coefficients : Array[Coefficient] = []
  for j in 0..<p {
    if covariance[j][j] <= 0.0 {
      raise Invalid("coefficient variance underflow or cancellation")
    }
    let standard_error = covariance[j][j].sqrt()
    coefficients.push({
      name: if j == 0 {
        "intercept"
      } else {
        names[j - 1]
      },
      estimate: estimates[j],
      standard_error,
      confidence: centered_interval(estimates[j], critical * standard_error),
    })
  }
  {
    model: REML,
    count: k,
    residual_df: df,
    tau2,
    residual_q,
    residual_heterogeneity_q,
    iterations,
    inference,
    alpha,
    coefficients: coefficients.copy(),
    covariance: covariance.map(row => row.copy()),
    fitted_coefficients: coefficients,
    fitted_covariance: covariance,
    prediction_center: center,
    prediction_scale: scale,
    effect_origin: origin,
    effect_scale: yscale,
    prediction_beta: fit.beta,
    prediction_adjustment: fit.adjustment,
    prediction_inverse: fit.inverse,
    prediction_factor: factor,
  }
}

///|
#derive(ToJson)
pub(all) struct RegressionPrediction {
  estimate : Double
  standard_error : Double
  confidence : Interval
  prediction : Interval?
}

///|
pub extend RegressionPrediction with ToJson::{to_json}

///|
/// Predict on the additive effect scale. Confidence describes the mean;
/// prediction adds residual heterogeneity for a new independent true effect.
/// Approximate prediction t intervals use k-p-1 df and are absent if df <= 1.
pub fn Regression::predict(
  self : Regression,
  moderators : Array[Double],
) -> RegressionPrediction raise SynthesisError {
  let p = self.fitted_coefficients.length()
  if moderators.length() != p - 1 {
    raise Invalid("prediction row width differs from fitted model")
  }
  for a in moderators {
    require_finite(a, "prediction moderator")
  }
  let (estimate, standard_error) = if p == 1 {
    let intercept = self.fitted_coefficients[0]
    (intercept.estimate, intercept.standard_error)
  } else {
    self.prediction_moments(moderators)
  }
  let variance = standard_error * standard_error
  require_finite(estimate, "predicted mean")
  require_finite(variance, "prediction mean variance")
  if variance <= 0.0 {
    raise Invalid("prediction mean variance underflow")
  }
  let critical = match self.inference {
    Normal => normal_critical(self.alpha)
    ModifiedHK => student_critical(self.alpha, self.residual_df)
  }
  let confidence = centered_interval(estimate, critical * standard_error)
  let prediction = if self.residual_df <= 1 {
    None
  } else {
    Some(
      centered_interval(
        estimate,
        student_critical(self.alpha, self.residual_df - 1) *
        (self.tau2 + variance).sqrt(),
      ),
    )
  }
  { estimate, standard_error, confidence, prediction, }
}

///|
fn Regression::prediction_moments(
  self : Regression,
  moderators : Array[Double],
) -> (Double, Double) raise SynthesisError {
  let p = self.fitted_coefficients.length()
  // Never evaluate x' Cov(raw beta) x in original coordinates: large
  // moderator origins turn a small positive variance into subtraction of
  // enormous rounded terms. Retain the fitted QR coordinates for BOTH mean
  // and uncertainty. Cov(beta_scaled) = R^-1 R^-T, so variance is a sum of
  // squares, not a potentially negative quadratic-form cancellation.
  let x = Array::makei(p, j => {
    if j == 0 {
      1.0
    } else {
      (moderators[j - 1] - self.prediction_center[j - 1]) /
      self.prediction_scale[j - 1]
    }
  })
  for a in x {
    require_finite(a, "scaled prediction moderator")
  }
  // Return to effect units before summation, exactly as for the raw
  // intercept. A new prediction row can have an inexact translation even
  // when every training row was exactly representable.
  let row = x.map(a => a * self.effect_scale)
  let tails = zeros(p)
  for j in 1..<p {
    let a = moderators[j - 1]
    let b = self.prediction_center[j - 1]
    tails[j] = difference_tail(a, b, a - b) /
      self.prediction_scale[j - 1] *
      self.effect_scale
  }
  let estimate = fitted_sum(
    row,
    self.prediction_beta,
    self.prediction_adjustment,
    self.effect_origin,
    extra=fitted_sum(
      tails,
      self.prediction_beta,
      self.prediction_adjustment,
      0.0,
    ),
  )
  let components = Array::makei(p, l => {
    accurate_sum(Array::makei(p, j => x[j] * self.prediction_inverse[j][l]))
  })
  let mut largest = 0.0
  for a in components {
    require_finite(a, "prediction QR projection")
    largest = largest.max(a.abs())
  }
  if largest <= 0.0 {
    raise Invalid("prediction mean variance underflow")
  }
  let mut sum_squares = 0.0
  for a in components {
    let scaled = a / largest
    sum_squares = sum_squares + scaled * scaled
  }
  let standard_error = self.effect_scale *
    (largest * (sum_squares * self.prediction_factor).sqrt())
  (estimate, standard_error)
}

///|
/// Intercept-only REML uses exactly the regression variance-component engine.
pub fn tau_reml(studies : Array[Study]) -> Double raise SynthesisError {
  validate_studies(studies, 2)
  let (vscale, _, y, v) = scaled_effects(studies)
  let (tau, _, _) = solve_reml(Array::makei(studies.length(), _ => [1.0]), y, v)
  let tau2 = tau * vscale
  require_finite(tau2, "REML tau2")
  if tau > 0.0 && tau2 == 0.0 {
    raise Invalid("REML variance underflow")
  }
  tau2
}

///|
pub fn random_reml(studies : Array[Study]) -> Pool raise SynthesisError {
  pool_at(studies, tau_reml(studies))
}
