///|
fn assert_same_regression_prediction(
  a : RegressionPrediction,
  b : RegressionPrediction,
  tolerance : Double,
) -> Unit raise {
  for
    (x, y) in [
      (a.estimate, b.estimate),
      (a.standard_error, b.standard_error),
      (a.confidence.lower, b.confidence.lower),
      (a.confidence.upper, b.confidence.upper),
    ] {
    assert_true((x - y).abs() <= tolerance * (1.0 + x.abs()))
  }
  match (a.prediction, b.prediction) {
    (Some(x), Some(y)) => {
      assert_true(
        (x.lower - y.lower).abs() <= tolerance * (1.0 + x.lower.abs()),
      )
      assert_true(
        (x.upper - y.upper).abs() <= tolerance * (1.0 + x.upper.abs()),
      )
    }
    (None, None) => ()
    _ => fail("prediction availability changed under recoding")
  }
}

///|
test "origin shift cannot reverse prediction interval zero inclusion" {
  let studies = Array::makei(8, i => study(i.to_string(), 1.0, 1.0))
  for inference in [Normal, ModifiedHK] {
    for offset in [0.0, 2.0e8, -2.0e8, 1.0e12, -1.0e12] {
      let fit = meta_regression(
        studies,
        Array::makei(8, i => [offset + i.to_double()]),
        ["dose"],
        inference~,
      )
      let pred = fit.predict([offset + 3.5])
      assert_true((pred.estimate - 1.0).abs() < 1.0e-12)
      // At the weighted design center, variance = 1/k, independently of origin.
      assert_true((pred.standard_error - (1.0 / 8.0).sqrt()).abs() < 1.0e-12)
      guard pred.prediction is Some(interval) else { fail("missing interval") }
      assert_true((interval.lower - 0.0911620762).abs() < 3.0e-6)
      assert_true(interval.lower > 0.0)
    }
  }
}

///|
test "nonzero slopes retain mean and both intervals after large shifts" {
  let studies = Array::makei(8, i => {
    study(i.to_string(), 0.25 * i.to_double() + (i % 3).to_double(), 0.5)
  })
  for inference in [Normal, ModifiedHK] {
    let base = meta_regression(
      studies,
      Array::makei(8, i => [i.to_double()]),
      ["dose"],
      inference~,
    )
    for offset in [2.0e8, 1.0e12, -1.0e12] {
      let shifted = meta_regression(
        studies,
        Array::makei(8, i => [offset + i.to_double()]),
        ["dose"],
        inference~,
      )
      for point in [-2.0, 0.0, 3.5, 8.0, 20.0] {
        assert_same_regression_prediction(
          base.predict([point]),
          shifted.predict([offset + point]),
          1.0e-11,
        )
      }
    }
  }
}

///|
test "multiple moderators preserve predictions under shifts signed units and permutation" {
  let rows = Array::makei(12, i => [i.to_double(), (i % 4).to_double()])
  let studies = Array::makei(12, i => {
    study(
      i.to_string(),
      0.5 * rows[i][0] - rows[i][1] + (i % 3).to_double(),
      1.0,
    )
  })
  for inference in [Normal, ModifiedHK] {
    let base = meta_regression(studies, rows, ["x", "z"], inference~)
    let shifted = meta_regression(
      Array::makei(12, i => studies[11 - i]),
      Array::makei(12, i => {
        [1.0e12 - 8.0 * rows[11 - i][0], -2.0e8 + rows[11 - i][1] / 256.0]
      }),
      ["x", "z"],
      inference~,
    )
    assert_true((base.tau2() - shifted.tau2()).abs() < 1.0e-10)
    for row in [[0.0, 0.0], [5.5, 1.5], [-3.0, 5.0]] {
      assert_same_regression_prediction(
        base.predict(row),
        shifted.predict([1.0e12 - 8.0 * row[0], -2.0e8 + row[1] / 256.0]),
        1.0e-10,
      )
    }
  }
}

///|
test "failed prediction does not corrupt retained stable fit" {
  let s = Array::makei(8, i => study(i.to_string(), i.to_double(), 1.0))
  let fit = meta_regression(s, Array::makei(8, i => [1.0e12 + i.to_double()]), [
    "x",
  ])
  let before = fit.predict([1.0e12 + 2.5])
  for bad in [[], [1.0 / 0.0], [1.0e308]] {
    let rejected = try {
      ignore(fit.predict(bad))
      false
    } catch {
      _ => true
    }
    assert_true(rejected)
  }
  assert_same_regression_prediction(before, fit.predict([1.0e12 + 2.5]), 0.0)
}

///|
test "correlated moderator covariance factor agrees with prediction and independent coding" {
  let rows = Array::makei(12, i => {
    [(i - 4).to_double(), (i * i % 7).to_double()]
  })
  let s = Array::makei(12, i => {
    study(i.to_string(), 1.0 + 0.25 * rows[i][0] + 0.5 * rows[i][1], 1.0)
  })
  for inference in [Normal, ModifiedHK] {
    let direct = meta_regression(s, rows, ["x", "z"], inference~)
    for offset in [0.0, 1048576.0, 268435456.0] {
      let correlated = meta_regression(
        s,
        Array::makei(12, i => {
          [offset + rows[i][0], offset + rows[i][0] + rows[i][1] / 1048576.0]
        }),
        ["x", "near-x"],
        inference~,
      )
      for row in [[0.0, 0.0], [2.0, 3.0], [1.0, -3.0]] {
        assert_same_regression_prediction(
          direct.predict(row),
          correlated.predict([
            offset + row[0],
            offset + row[0] + row[1] / 1048576.0,
          ]),
          5.0e-8,
        )
      }
      if offset == 0.0 {
        let pred = correlated.predict([0.0, 0.0])
        assert_true(
          (correlated.coefficients()[0].standard_error - pred.standard_error).abs() <
          1.0e-10,
        )
      }
    }
  }
}

///|
test "public array snapshots cannot alter future predictions or JSON" {
  let studies = regression_fixture()
  let fit = meta_regression(studies, [[0.0], [1.0], [2.0]], ["x"])
  let pool = fixed(studies)
  let report = fit.to_json().stringify()
  let summary = pool.to_json().stringify()
  let expected = fit.predict([1.0])
  fit.covariance[0][0] = 99.0
  fit.coefficients.clear()
  pool.weights[0] = 99.0
  assert_eq(fit.coefficients().length(), 2)
  assert_eq(pool.weights()[0], 1.0 / 3.0)
  assert_same_regression_prediction(expected, fit.predict([1.0]), 0.0)
  assert_eq(fit.to_json().stringify(), report)
  assert_eq(pool.to_json().stringify(), summary)
}

///|
test "REML score preserves the residual leverage of a near-dominant study" {
  // In a single residual contrast variance is v1 + v2 + 2*tau2.
  // A third, singleton level contributes no residual information.
  for v in [1.0e-12, 1.0e-14, 1.0e-16] {
    for d in [1.00000002, 1.0000001, 0.99999999] {
      let a = study("a", 0.0, v)
      let b = study("b", d, 1.0)
      let expected = ((d * d - 1.0 - v) / 2.0).max(0.0)
      for pair in [[a, b], [b, a]] {
        assert_true((tau_reml(pair) - expected).abs() < 1.0e-11)
        let model = meta_regression(
          [pair[0], pair[1], study("c", -1.0, 1.0)],
          [[0.0], [0.0], [1.0]],
          ["singleton"],
        )
        assert_true((model.tau2() - expected).abs() < 1.0e-11)
      }
    }
  }
}
