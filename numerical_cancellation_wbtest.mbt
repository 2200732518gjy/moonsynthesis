///|
test "REML finds an interior optimum despite equal bracket signs" {
  let studies = [
    study("A", 0.26, 1.0),
    study("B", -0.26, 1.0),
    study("C", -4.02, 4.0),
  ]
  let t = tau_reml(studies)
  assert_true((t - 0.20726344).abs() < 1.0e-7)
}

///|
test "exactly representable symmetric response orthogonal design" {
  let y = [5.0, 2.0e16, -2.0e16, 5.0]
  let studies = Array::makei(4, i => study(i.to_string(), y[i], 16.0))
  let rows = [[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0]]
  let fit = meta_regression(studies, rows, ["x", "z"], inference=Normal)
  let here = fit.predict([1.0, 1.0]).estimate
  let center = fit.predict([0.0, 0.0]).estimate
  assert_true((center - 2.5).abs() < 1.0e-10)
  assert_true(
    (fit.tau2 - 9.0).abs() < 1.0e-8 &&
    (here - 2.5).abs() < 1.0e-8 &&
    (fit.residual_heterogeneity_q - 1.5625).abs() < 1.0e-8,
  )
}

///|
test "reciprocal multiply loses the weighted sign" {
  let studies = [
    study("A", 1.0e16, 1.0),
    study("B", -1.17e18, 117.0),
    study("C", 1.0, 1.0),
  ]
  let mu = fixed(studies).estimate()
  assert_true((mu - 117.0 / 235.0).abs() < 1.0e-12)
}

///|
test "conventional scale orthogonal control" {
  let y = [5.0, 200.0, -200.0, 5.0]
  let studies = Array::makei(4, i => study(i.to_string(), y[i], 16.0))
  let fit = meta_regression(
    studies,
    [[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0]],
    ["x", "z"],
    inference=Normal,
  )
  let value = fit.predict([1.0, 1.0]).estimate
  assert_true((fit.tau2 - 9.0).abs() < 1.0e-8 && (value - 2.5).abs() < 1.0e-8)
}

///|
test "REML also detects a pair of roots before the first midpoint" {
  // The score has roots near 0.005 and 0.055; at 0, 0.125, 0.25 it is negative.
  let studies = [
    study("a", 0.28254213313447507, 1.0),
    study("b", -0.28254213313447507, 1.0),
    study("c", -3.980453733455437, 4.0),
  ]
  assert_true((tau_reml(studies) - 0.055).abs() < 1.0e-9)
}

///|
test "residual refinement survives repeated rows and sub-ulp slope corrections" {
  let rows = [[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0]]
  let y = [3.0, 2.0e16, -2.0e16, 7.0]
  for n in [4, 8, 12, 20] {
    let studies = Array::makei(n, i => study(i.to_string(), y[i % 4], 16.0))
    let fit = meta_regression(
      studies,
      Array::makei(n, i => rows[i % 4]),
      ["x", "z"],
      inference=Normal,
    )
    assert_true(
      (fit.residual_heterogeneity_q - n.to_double() * 25.0 / 64.0).abs() <
      1.0e-10,
    )
    assert_true((fit.predict([1.0, 1.0]).estimate - 0.5).abs() < 1.0e-10)
    assert_true((fit.predict([-1.0, -1.0]).estimate - 4.5).abs() < 1.0e-10)
  }
}

///|
test "intercept-only REML prediction equals compensated pooling" {
  for v in [1.0, 3.0, 10000.0] {
    let rows = [
      study("a", 1.0e16, v),
      study("b", -9999999999999998.0, v),
      study("c", 0.0, v),
    ]
    for inference in [Normal, ModifiedHK] {
      let summary = analyze(rows, model=REML, inference~)
      let fit = meta_regression(rows, [[], [], []], [], inference~)
      let pred = fit.predict([])
      assert_true(fit.coefficients[0].estimate == 2.0 / 3.0)
      assert_true(pred.estimate == summary.pool.estimate())
      assert_true(pred.standard_error == summary.standard_error)
      assert_true(fit.residual_q == summary.pool.residual_q())
    }
  }
}

///|
test "two-level moderator predicts each group mean despite cancellation" {
  let effects = [
    1.0e16, -9999999999999998.0, 0.0, 1.0e16, -9999999999999996.0, 0.0,
  ]
  let x = [[1.0], [1.0], [1.0], [-1.0], [-1.0], [-1.0]]
  for v in [1.0, 2.0, 3.0, 0.001, 10000.0] {
    let rows = Array::makei(6, i => study(i.to_string(), effects[i], v))
    let fit = meta_regression(rows, x, ["group"], inference=Normal)
    assert_true((fit.predict([1.0]).estimate - 2.0 / 3.0).abs() < 1.0e-12)
    assert_true((fit.predict([-1.0]).estimate - 4.0 / 3.0).abs() < 1.0e-12)
  }
}

///|
test "zero-point prediction matches the fitted intercept and its interval" {
  for (n, a, v) in [(6, 0.0, 0.4), (2, 0.0, 1.0), (3, 2.0, 0.5), (2, 0.0, 0.5)] {
    let rows = Array::makei(n + 2, i => {
      study(
        i.to_string(),
        if i < n {
          -1.0e16
        } else if i == n {
          a
        } else {
          a + 2.0
        },
        v,
      )
    })
    let fit = meta_regression(
      rows,
      Array::makei(n + 2, i => if i < n { [1.0] } else { [0.0] }),
      ["group"],
      inference=Normal,
    )
    let pred = fit.predict([0.0])
    let intercept = fit.coefficients()[0]
    assert_true((pred.estimate - (a + 1.0)).abs() < 1.0e-11)
    assert_true((pred.estimate - intercept.estimate).abs() < 1.0e-11)
    assert_true(
      (pred.confidence.lower - intercept.confidence.lower).abs() < 1.0e-11,
    )
    if n == 6 {
      assert_true(pred.confidence.lower > 0.0)
    }
  }
}

///|
test "between-level shifts preserve residual dispersion and REML" {
  for
    (n, a, b, v) in [
      (3, -1.0, 1.0, 0.5),
      (3, 1.0, 3.0, 0.5),
      (2, 1.0, 1.0, 0.5),
      (6, 1.0, 1.0, 0.4),
    ] {
    let ys = Array::make(n, -1.0e16)
    ys.push(a)
    ys.push(b)
    let rows = Array::makei(n + 2, i => study(i.to_string(), ys[i], v))
    let ss = (a - b) * (a - b) / 2.0
    for (u, w) in [(1.0, 0.0), (-7.0, 2.0), (1.0, 2.7)] {
      let x = Array::makei(n + 2, i => if i < n { [u] } else { [w] })
      if n == 6 && w == 2.7 {
        // Raw intercept ~ -1.588e16 has ULP 2, but its CI radius is < 1.
        assert_true(
          try {
            ignore(meta_regression(rows, x, ["group"], inference=Normal))
            false
          } catch {
            Invalid(msg) =>
              msg == "interval radius is not representable at this center"
          },
        )
        let wider = Array::makei(n + 2, i => study(i.to_string(), ys[i], 16.0))
        let fit = meta_regression(wider, x, ["group"], inference=Normal)
        assert_true((fit.predict([w]).estimate - 1.0).abs() < 1.0e-10)
        assert_true(fit.residual_heterogeneity_q < 1.0e-10 && fit.tau2 == 0.0)
        continue
      }
      let fit = meta_regression(rows, x, ["group"], inference=Normal)
      assert_true((fit.residual_heterogeneity_q - ss / v).abs() < 1.0e-10)
      assert_true(
        (fit.tau2 - (ss / n.to_double() - v).max(0.0)).abs() < 1.0e-10,
      )
      assert_true((fit.predict([w]).estimate - (a + b) / 2.0).abs() < 1.0e-10)
    }
  }
}

///|
test "separated means remain accurate even with large within-group residuals" {
  let y = [-1.0e16, -1.01e16, -0.99e16, 1.0e16, -9999999999999998.0, 1.0]
  let s = Array::makei(6, i => study(i.to_string(), y[i], 16.0))
  let fit = meta_regression(
    s,
    Array::makei(6, i => if i < 3 { [0.1] } else { [1.1] }),
    ["level"],
    inference=Normal,
  )
  assert_true((fit.predict([1.1]).estimate - 1.0).abs() < 1.0e-10)
}

///|
test "non-dyadic normalized design must not create artificial residuals" {
  let x = [-3.0, -2.0, 0.0, 0.0, 1.0, 3.0]
  let y = [-3.0e16, -2.0e16, -1.0, 1.0, 1.0e16, 3.0e16]
  let fit = meta_regression(
    Array::makei(6, i => study(i.to_string(), y[i], 16.0)),
    x.map(a => [a]),
    ["dose"],
    inference=Normal,
  )
  assert_true((fit.residual_heterogeneity_q - 0.125).abs() < 1.0e-11)
  assert_true(fit.predict([0.0]).estimate.abs() < 1.0e-11)
}

///|
test "within-level cancellation is independent of the global peak" {
  for r in [1.0e9, 1.0e10] {
    let y = [1.0e16, 1.0e16, 1.0e16, r, 1.0, -r + 2.0]
    let s = Array::makei(6, i => study(i.to_string(), y[i], 16.0))
    let fit = meta_regression(
      s,
      Array::makei(6, i => if i < 3 { [0.1] } else { [1.1] }),
      ["level"],
      inference=Normal,
    )
    assert_true((fit.predict([1.1]).estimate - 1.0).abs() < 1.0e-10)
  }
}
