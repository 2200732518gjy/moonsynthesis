///|
/// A weighted fit in dimensionless variance/effect and centered design units.
priv struct QrFit {
  beta : Array[Double]
  adjustment : Array[Double]
  inverse : Array[Array[Double]]
  residual_q : Double
  trace : Double
  score : Double
  objective : Double
}

///|
fn zeros(n : Int32) -> Array[Double] {
  Array::make(n, 0.0)
}

///|
/// Initial projection and triangular solve in the weighted design.
fn qr_coefficients(
  q : Array[Array[Double]],
  r : Array[Array[Double]],
  weights : Array[Double],
  y : Array[Double],
) -> Array[Double] raise SynthesisError {
  let p = q.length()
  let k = y.length()
  let beta = zeros(p)
  for j in 0..<p {
    // Summing rounded products accurately is not enough: their individual
    // errors can be larger than the entire projection of opposite effects.
    let terms : Array[Double] = []
    for i in 0..<k {
      let a = q[j][i] * weights[i].sqrt()
      let term = a * y[i]
      terms.push(term)
      terms.push(product_tail(a, y[i], term))
    }
    beta[j] = accurate_sum(terms)
  }
  for rev in 0..<p {
    let j = p - 1 - rev
    beta[j] = accurate_sum(
        Array::makei(p - j, l => {
          if l == 0 {
            beta[j]
          } else {
            -r[j][j + l] * beta[j + l]
          }
        }),
      ) /
      r[j][j]
    require_finite(beta[j], "regression coefficient")
  }
  beta
}

///|
/// Sum the offset, products and correction together, not two rounded means.
/// The correction may be smaller than one ulp of an individual coefficient.
fn fitted_sum(
  row : Array[Double],
  beta : Array[Double],
  adjustment : Array[Double],
  offset : Double,
  extra~ : Double = 0.0,
) -> Double {
  accurate_sum(fitted_terms(row, beta, adjustment, offset, extra))
}

///|
fn fitted_terms(
  row : Array[Double],
  beta : Array[Double],
  adjustment : Array[Double],
  offset : Double,
  extra : Double,
) -> Array[Double] {
  let terms = [offset, extra]
  for j in 0..<beta.length() {
    let a = row[j]
    let term = a * beta[j]
    terms.push(term)
    if a != 0.0 && a.abs() != 1.0 {
      terms.push(product_tail(a, beta[j], term))
    }
    if adjustment.length() != 0 {
      terms.push(a * adjustment[j])
    }
  }
  terms
}

///|
// With large *noisy* effects a small level mean can still be swamped by
// rounding the residuals or projecting them onto rounded Q columns. Evaluate
// X'W(y-X beta) with both parts of each residual, product and division. Apply
// the existing triangular factors to this correction, never form X'WX.
fn refine_fit(
  x : Array[Array[Double]],
  y : Array[Double],
  v : Array[Double],
  tau : Double,
  beta : Array[Double],
  inverse : Array[Array[Double]],
) -> Array[Double] {
  let p = beta.length()
  let projections : Array[Array[Double]] = Array::makei(p, _ => [])
  for i in 0..<y.length() {
    let (sum, tail) = sum_parts(fitted_terms(x[i], beta, [], -y[i], 0.0))
    let d = v[i] + tau
    let d_tail = difference_tail(v[i], -tau, d)
    let high = -sum / d
    let back = high * d
    let low = (-sum - back - product_tail(high, d, back) - tail - high * d_tail) /
      d
    for j in 0..<p {
      let a = x[i][j]
      let term = high * a
      projections[j].push(term)
      projections[j].push(product_tail(high, a, term) + low * a)
    }
  }
  let gradient = projections.map(accurate_sum)
  let z = Array::makei(p, j => {
    accurate_sum(Array::makei(j + 1, i => inverse[i][j] * gradient[i]))
  })
  Array::makei(p, j => {
    accurate_sum(Array::makei(p - j, i => inverse[j][j + i] * z[j + i]))
  })
}

///|
/// Modified Gram-Schmidt with a second orthogonalization pass. No normal
/// equations or unguarded inverse are used to estimate coefficients.
fn weighted_qr(
  x : Array[Array[Double]],
  y : Array[Double],
  v : Array[Double],
  tau : Double,
) -> QrFit raise SynthesisError {
  let k = y.length()
  let p = x[0].length()
  let q : Array[Array[Double]] = []
  let norms = zeros(p)
  let r = Array::makei(p, _ => zeros(p))
  let weights = Array::makei(k, i => 1.0 / (v[i] + tau))
  for j in 0..<p {
    let col = Array::makei(k, i => x[i][j] * weights[i].sqrt())
    let mut original = 0.0
    for a in col {
      original = original + a * a
    }
    norms[j] = original.sqrt()
    for _pass in 0..<2 {
      for l in 0..<j {
        let dot = accurate_sum(Array::makei(k, i => q[l][i] * col[i]))
        r[l][j] = r[l][j] + dot
        for i in 0..<k {
          col[i] = col[i] - dot * q[l][i]
        }
      }
    }
    let mut norm = 0.0
    for a in col {
      norm = norm + a * a
    }
    norm = norm.sqrt()
    require_finite(norm, "weighted design norm")
    if norm <= 1.0e-10 * norms[j] || norm <= 0.0 {
      raise Invalid("rank deficient or ill-conditioned moderator design")
    }
    r[j][j] = norm
    for i in 0..<k {
      col[i] = col[i] / norm
    }
    q.push(col)
  }
  let beta = qr_coefficients(q, r, weights, y)
  // Triangular solves yield R^-1, and hence (X'WX)^-1 = R^-1 R^-T.
  let inverse = Array::makei(p, _ => zeros(p))
  for col in 0..<p {
    for rev in 0..<p {
      let j = p - 1 - rev
      let mut a = if j == col { 1.0 } else { 0.0 }
      for l in (j + 1)..<p {
        a = a - r[j][l] * inverse[l][col]
      }
      inverse[j][col] = a / r[j][j]
    }
  }
  // Frobenius condition of the column-normalized weighted design. Unlike
  // individual QR pivots this also catches dependencies spread over columns.
  let mut inverse_norm_sq = 0.0
  for j in 0..<p {
    for a in inverse[j] {
      let z = norms[j] * a
      inverse_norm_sq = inverse_norm_sq + z * z
    }
  }
  require_finite(inverse_norm_sq, "weighted design conditioning")
  if inverse_norm_sq * p.to_double() >= 1.0e20 {
    raise Invalid("rank deficient or ill-conditioned moderator design")
  }
  // Do not switch algorithms based on the global peak: even a relatively
  // small residual can dwarf another level's signal. Keep the correction
  // separate when it would round away in a large coefficient.
  let adjustment = if p == 1 {
    []
  } else {
    refine_fit(x, y, v, tau, beta, inverse)
  }
  let residuals = zeros(k)
  let mut score = 0.0
  let mut trace = 0.0
  for i in 0..<k {
    let residual = -fitted_sum(x[i], beta, adjustment, -y[i])
    let mut leverage = 0.0
    for j in 0..<p {
      leverage = leverage + q[j][i] * q[j][i]
    }
    // H = Q Q' is a projector: sum_{l != i} H_il^2 = h_i (1-h_i).
    // Subtracting h_i from 1 directly near unit leverage can erase a full
    // term of tr(P) once multiplied by the dominant observation's weight.
    let deficit = if leverage > 0.9 {
      let mut off_diag = 0.0
      for l in 0..<k {
        if l != i {
          let h = accurate_sum(Array::makei(p, j => q[j][i] * q[j][l]))
          off_diag = off_diag + h * h
        }
      }
      off_diag / leverage
    } else {
      1.0 - leverage
    }
    residuals[i] = residual * weights[i].sqrt()
    trace = trace + weights[i] * deficit
    // 2*d log L_REML / d tau = y'P^2 y - tr(P).
    score = score + weights[i] * (residuals[i] * residuals[i] - deficit)
  }
  let residual_q = residual_squares(residuals)
  require_finite(score, "REML score")
  // Minus twice restricted log-likelihood up to constants independent of tau.
  let mut objective = residual_q
  for a in v {
    objective = objective + @math.ln(a + tau)
  }
  for j in 0..<p {
    objective = objective + 2.0 * @math.ln(r[j][j])
  }
  require_finite(objective, "restricted likelihood")
  { beta, adjustment, inverse, residual_q, trace, score, objective, }
}

///|
/// In orthogonal residual contrasts S = A-B, with A=sum z²/(lambda+t)²
/// and B=sum 1/(lambda+t). All lambda >= 1 after scaling. Throughout a
/// bracket, -2 B rho² <= S'' <= 6 A rho² at left-hand A,B, where
/// rho=min(B,1/(1+t)) bounds the largest eigenvalue of P. Bound the
/// interpolation error by max curvature * width² / 8 and the deviation
/// from the secant slope by max curvature * width / 2. Split unless we
/// can exclude a hidden crossing, or reach floating-point resolution.
fn needs_subdivision(
  t : Double,
  lo : QrFit,
  width : Double,
  hi : QrFit,
) -> Bool {
  let b = lo.trace
  let a = (lo.score + b).max(0.0)
  let h = width * b.min(1.0 / (1.0 + t))
  let h2 = h * h
  if h2 <= 1.0e-15 || (hi.score - lo.score).abs() > (3.0 * a).max(b) * h2 {
    return false
  }
  lo.score.max(hi.score) + 0.25 * b * h2 > 0.0 &&
  lo.score.min(hi.score) - 0.75 * a * h2 <= 0.0
}

///|
/// Compare the boundary with interior maxima, refining ambiguous brackets.
/// Stop once Q <= 1: y'P²y <= tr(P) Q and Q is nonincreasing thereafter.
fn solve_reml(
  x : Array[Array[Double]],
  y : Array[Double],
  v : Array[Double],
) -> (Double, QrFit, Int32) raise SynthesisError {
  let mut previous = weighted_qr(x, y, v, 0.0)
  // Equal variances give the closed-form residual mean square minus v.
  // Avoid comparing nearly equal objective values for roots close to zero.
  if v.all(a => a == v[0]) {
    let df = (y.length() - x[0].length()).to_double()
    let root = v[0] * (previous.residual_q / df - 1.0)
    if root <= 0.0 {
      return (0.0, previous, 0)
    }
    require_finite(root, "REML variance")
    // A common weight multiplier leaves beta unchanged. Refitting can
    // perturb huge, cancelling coefficients by an entire small residual.
    let ratio = previous.residual_q / df
    let scale = ratio.sqrt()
    let fit : QrFit = {
      beta: previous.beta,
      adjustment: previous.adjustment,
      inverse: previous.inverse.map(row => row.map(a => a * scale)),
      residual_q: df,
      score: 0.0,
      trace: df / (v[0] + root),
      objective: previous.objective -
      previous.residual_q +
      df * (1.0 + @math.ln(ratio)),
    }
    return (root, fit, 1)
  }
  let boundary_excluded = previous.score > 0.0
  let mut best = previous
  let mut tau = 0.0
  let mut left = 0.0
  let mut iterations = 0
  while previous.residual_q > 1.0 {
    if iterations >= 8192 {
      raise Invalid("REML search failed to converge")
    }
    let right = left + 0.25 * (1.0 + left)
    require_finite(right, "REML bracket")
    let current = weighted_qr(x, y, v, right)
    iterations = iterations + 1
    let pending = [(left, previous, right, current)]
    while pending.length() > 0 {
      let (a, start, b, end) = pending.pop().unwrap()
      if iterations >= 8192 {
        raise Invalid("REML search failed to converge")
      }
      if needs_subdivision(a, start, b - a, end) {
        let mid = a + (b - a) / 2.0
        let fit = weighted_qr(x, y, v, mid)
        iterations = iterations + 1
        pending.push((mid, fit, b, end))
        pending.push((a, start, mid, fit))
        continue
      }
      if start.score <= 0.0 || end.score > 0.0 {
        continue
      }
      let mut lo = a
      let mut hi = b
      while hi - lo > 1.0e-13 * (1.0 + lo) {
        if iterations >= 8191 {
          raise Invalid("REML search failed to converge")
        }
        let mid = lo + (hi - lo) / 2.0
        let fit = weighted_qr(x, y, v, mid)
        iterations = iterations + 1
        if fit.score > 0.0 {
          lo = mid
        } else {
          hi = mid
        }
      }
      let root = lo + (hi - lo) / 2.0
      let fit = weighted_qr(x, y, v, root)
      iterations = iterations + 1
      // A positive score at zero rules out the boundary even when the
      // objective gain is smaller than a single rounding unit.
      // Inside the bisection tolerance the sign may only be QR roundoff.
      if root > 1.0e-13 &&
        ((tau == 0.0 && boundary_excluded) || fit.objective < best.objective) {
        best = fit
        tau = root
      }
    }
    previous = current
    left = right
  }
  (tau, best, if tau == 0.0 { 0 } else { iterations })
}
