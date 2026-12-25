///|
/// Hedges g using J=1-3/(4df-1), a documented small-sample approximation.
/// The variance convention matches statsmodels effectsize_smd: N/(n1*n0)+g²/(2(N-3.94)).
/// All inputs must measure the same construct; the library cannot establish this.
pub fn hedges_g(
  id : String,
  treatment : Arm,
  control : Arm,
  group~ : String = "",
) -> Study raise SynthesisError {
  validate_arm(treatment)
  validate_arm(control)
  let nt = treatment.n.to_double()
  let nc = control.n.to_double()
  let df = nt + nc - 2.0
  // Work in units of the larger SD. Squaring an SD in physical units
  // can overflow or round to a subnormal even for a unit contrast.
  let scale = treatment.sd.max(control.sd)
  if scale <= 0.0 {
    raise Invalid("standardized difference requires positive pooled SD")
  }
  let a = treatment.sd / scale
  let b = control.sd / scale
  let pooled = (((nt - 1.0) * a * a + (nc - 1.0) * b * b) / df).sqrt()
  let delta = treatment.mean - control.mean
  let standardized = if delta.is_inf() {
    (treatment.mean / scale - control.mean / scale) / pooled
  } else if scale >= 1.0 {
    delta / (scale * pooled)
  } else {
    delta / scale / pooled
  }
  let j = 1.0 - 3.0 / (4.0 * df - 1.0)
  let effect = j * standardized
  if effect == 0.0 && treatment.mean != control.mean {
    raise Invalid("standardized effect underflow")
  }
  let variance = (nt + nc) / (nt * nc) +
    effect * (effect / (2.0 * (nt + nc - 3.94)))
  study(id, effect, variance, group~)
}
