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
    if names[j].trim().length() == 0 ||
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
    scale[j] = (hi - center[j]).abs().max((lo - center[j]).abs())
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
  let mut vscale = studies[0].variance
  for s in studies {
    vscale = vscale.min(s.variance)
  }
  let yscale = vscale.sqrt()
  let origin = studies[0].effect
  let y = Array::makei(k, i => (studies[i].effect - origin) / yscale)
  let v = Array::makei(k, i => studies[i].variance / vscale)
  for i in 0..<k {
    require_finite(y[i], "scaled effect")
    require_finite(v[i], "scaled variance")
  }
  let residual_heterogeneity_q = weighted_qr(x, y, v, 0.0).residual_q
  let (tau, fit, iterations) = solve_reml(x, y, v)
  let tau2 = tau * vscale
  require_finite(tau2, "REML tau2")
  let df = k - p
  let factor = match inference {
    Normal => 1.0
    ModifiedHK => (fit.residual_q / df.to_double()).max(1.0)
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
  for j in 0..<p {
    for h in 0..<p {
      estimates[j] = estimates[j] + transform[j][h] * fit.beta[h]
      for l in 0..<p {
        coefficient_root[j][h] = coefficient_root[j][h] +
          transform[j][l] * fit.inverse[l][h]
      }
      coefficient_root[j][h] = coefficient_root[j][h] * factor.sqrt()
      require_finite(coefficient_root[j][h], "coefficient covariance factor")
    }
    if j == 0 {
      estimates[j] = estimates[j] + origin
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
    residual_q: fit.residual_q,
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
  let mut scaled_mean = 0.0
  let components = zeros(p)
  let mut largest = 0.0
  for j in 0..<p {
    require_finite(x[j], "scaled prediction moderator")
    scaled_mean = scaled_mean + x[j] * self.prediction_beta[j]
    for l in 0..<p {
      components[l] = components[l] + x[j] * self.prediction_inverse[j][l]
    }
  }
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
  let estimate = self.effect_origin + self.effect_scale * scaled_mean
  let standard_error = self.effect_scale *
    (largest * (sum_squares * self.prediction_factor).sqrt())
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
/// Intercept-only REML uses exactly the regression variance-component engine.
pub fn tau_reml(studies : Array[Study]) -> Double raise SynthesisError {
  let fit = meta_regression(
    studies,
    Array::makei(studies.length(), _ => []),
    [],
    inference=Normal,
  )
  fit.tau2
}

///|
pub fn random_reml(studies : Array[Study]) -> Pool raise SynthesisError {
  pool_at(studies, tau_reml(studies))
}
