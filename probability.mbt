///|
/// Let f(x) = (Phi(x)-1/2)/phi(x). Then f' = 1 + x*f, f(0) = 0.
/// Thus f(x) = x + x^3/3 + x^5/(3*5) + ... with positive terms on [0,4].
fn normal_center_mass(x : Double) -> Double {
  let square = x * x
  let mut term = x
  let mut sum = x
  for n in 1..<81 {
    term = term * square / (2 * n + 1).to_double()
    if sum + term == sum {
      break
    }
    sum = sum + term
  }
  sum * @math.exp(-0.5 * square) / (2.0 * @math.PI).sqrt()
}

///|
/// Two-sided normal critical value. alpha >= 0.0001 implies z < 4.
pub fn normal_critical(alpha : Double) -> Double raise SynthesisError {
  require_alpha(alpha)
  let target = (1.0 - alpha) / 2.0
  let mut low = 0.0
  let mut high = 4.0
  for _ in 0..<52 {
    let mid = (low + high) / 2.0
    if normal_center_mass(mid) < target {
      low = mid
    } else {
      high = mid
    }
  }
  (low + high) / 2.0
}

///|
fn require_alpha(alpha : Double) -> Unit raise SynthesisError {
  require_finite(alpha, "alpha")
  if alpha < 0.0001 || alpha > 0.5 {
    raise Invalid("alpha must be in [0.0001,0.5]")
  }
}

///|
/// Lanczos log-gamma for positive arguments. The coefficient table follows the
/// Apache Commons Math 3.6.1 Gamma implementation; see THIRD_PARTY_NOTICES.md.
fn log_gamma(z : Double) -> Double {
  let c = [
    0.99999999999999709182, 57.156235665862923517, -59.597960355475491248, 14.136097974741747174,
    -0.49191381609762019978, 0.33994649984811888699e-4, 0.46523628927048575665e-4,
    -0.98374475304879564677e-4, 0.15808870322491248884e-3, -0.21026444172410488319e-3,
    0.21743961811521264320e-3, -0.16431810653676389022e-3, 0.84418223983852743293e-4,
    -0.26190838401581408670e-4, 0.36899182659531622704e-5,
  ]
  let mut sum = c[0]
  for i in 1..<c.length() {
    sum = sum + c[i] / (z + i.to_double())
  }
  let t = z + 607.0 / 128.0 + 0.5
  (z + 0.5) * @math.ln(t) - t + 0.9189385332046727 + @math.ln(sum / z)
}

///|
/// Modified Lentz continued fraction for the incomplete beta function.
fn beta_fraction(a : Double, b : Double, x : Double) -> Double {
  let qab = a + b
  let qap = a + 1.0
  let qam = a - 1.0
  let tiny = 1.0e-300
  let mut c = 1.0
  let mut d = 1.0 - qab * x / qap
  if d.abs() < tiny {
    d = tiny
  }
  d = 1.0 / d
  let mut h = d
  for m in 1..<401 {
    let md = m.to_double()
    let m2 = 2.0 * md
    let mut aa = md * (b - md) * x / ((qam + m2) * (a + m2))
    d = 1.0 + aa * d
    if d.abs() < tiny {
      d = tiny
    }
    c = 1.0 + aa / c
    if c.abs() < tiny {
      c = tiny
    }
    d = 1.0 / d
    h = h * d * c
    aa = -(a + md) * (qab + md) * x / ((a + m2) * (qap + m2))
    d = 1.0 + aa * d
    if d.abs() < tiny {
      d = tiny
    }
    c = 1.0 + aa / c
    if c.abs() < tiny {
      c = tiny
    }
    d = 1.0 / d
    let delta = d * c
    h = h * delta
    if (delta - 1.0).abs() < 3.0e-14 {
      break
    }
  }
  h
}

///|
fn regularized_beta(a : Double, b : Double, x : Double) -> Double {
  if x <= 0.0 {
    return 0.0
  }
  if x >= 1.0 {
    return 1.0
  }
  let bt = @math.exp(
    log_gamma(a + b) -
    log_gamma(a) -
    log_gamma(b) +
    a * @math.ln(x) +
    b * @math.ln(1.0 - x),
  )
  if x < (a + 1.0) / (a + b + 2.0) {
    bt * beta_fraction(a, b, x) / a
  } else {
    1.0 - bt * beta_fraction(b, a, 1.0 - x) / b
  }
}

///|
/// Student t upper-tail critical value for a two-sided confidence level.
pub fn student_critical(
  alpha : Double,
  df : Int32,
) -> Double raise SynthesisError {
  require_alpha(alpha)
  if df < 1 || df > 10000 {
    raise Invalid("degrees of freedom must be 1..10000")
  }
  let nu = df.to_double()
  let mut low = 0.0
  let mut high = 10000.0
  for _ in 0..<90 {
    let mid = (low + high) / 2.0
    let p = regularized_beta(nu / 2.0, 0.5, nu / (nu + mid * mid))
    if p > alpha {
      low = mid
    } else {
      high = mid
    }
  }
  (low + high) / 2.0
}
