///|
test "fixed pooling is weighted and copies results" {
  let s = [study("a", 1.0, 1.0), study("b", 3.0, 1.0)]
  let p = fixed(s)
  assert_eq(p.estimate(), 2.0)
  assert_eq(p.variance(), 0.5)
  assert_eq(p.residual_q(), 2.0)
  let w = p.weights()
  w[0] = 99.0
  assert_eq(p.weights()[0], 0.5)
  assert_eq(p.tau2(), 0.0)
}

///|
test "inverse variance ratio and unrepresentable residuals" {
  let s = [study("a", 0.0, 1.0), study("b", 10.0, 4.0)]
  assert_true((fixed(s).estimate() - 2.0).abs() < 1.0e-12)
  assert_true(
    try {
      ignore(pool_at(s, -1.0))
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      ignore(fixed([study("a", 1.0e308, 1.0), study("b", -1.0e308, 1.0)]))
      false
    } catch {
      _ => true
    },
  )
}

///|
test "a large tau does not erase the contrast between sampling variances" {
  let a = study("a", 1.0e16, 1.0)
  let b = study("b", -1.0e16, 2.0)
  for rows in [[a, b], [b, a]] {
    for t in [1.0e16, 2.0e16, 1.0e18] {
      assert_true(
        (pool_at(rows, t).estimate * (2.0 * t + 3.0) / 1.0e16 - 1.0).abs() <
        1.0e-13,
      )
    }
  }
}

///|
test "aggregate subnormal Q before rounding, or explicitly reject lost dispersion" {
  let rows = Array::makei(512, i => {
    study(i.to_string(), if i % 2 == 0 { 1.0e-162 } else { -1.0e-162 }, 1.0)
  })
  assert_eq(fixed(rows).residual_q.reinterpret_as_uint64(), 104UL)
  let tiny = [study("a", 0.0, 1.0), study("b", 1.0e-200, 1.0)]
  let lost = try {
    ignore(fixed(tiny))
    false
  } catch {
    _ => true
  }
  assert_true(lost)
  let contribution = try {
    ignore(summarize_studies(rows, model=Fixed, inference=Normal))
    false
  } catch {
    _ => true
  }
  assert_true(contribution)
  let x = Array::makei(512, i => [(i / 2 % 2).to_double()])
  assert_eq(
    meta_regression(rows, x, ["level"]).residual_q.reinterpret_as_uint64(),
    104UL,
  )
}

///|
test "positive REML variance must not silently round down to the zero boundary" {
  let rows = [study("a", 0.0, 1.0e-320), study("b", 1.41428e-160, 1.0e-320)]
  let lost = try {
    ignore(tau_reml(rows))
    false
  } catch {
    _ => true
  }
  assert_true(lost)
  let regression = try {
    ignore(meta_regression(rows, [[], []], []))
    false
  } catch {
    _ => true
  }
  assert_true(regression)
}
