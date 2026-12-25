///|
test "rank deficiency is independent of the order of columns" {
  let s = Array::makei(8, i => study(i.to_string(), i.to_double(), 1.0))
  let columns = Array::makei(8, i => {
    let a = i.to_double()
    let b = (i % 2).to_double()
    [a, b, 10000000.0 * a + b]
  })
  for
    order in [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] {
    let rejected = try {
      ignore(
        meta_regression(s, columns.map(row => order.map(j => row[j])), [
          "a", "b", "c",
        ]),
      )
      false
    } catch {
      _ => true
    }
    assert_true(rejected)
  }
  ignore(meta_regression(s, columns.map(row => [row[0], row[1]]), ["a", "b"]))
}

///|
test "nonzero interval radius cannot disappear on either side" {
  for center in [-1.0e17, 1.0e17, 9007199254740992.0] {
    let rejected = try {
      ignore(centered_interval(center, 1.0))
      false
    } catch {
      _ => true
    }
    assert_true(rejected)
  }
}

///|
test "distinct log endpoints cannot silently map to the same ratio" {
  let rejected = try {
    ignore(exponentiate_interval({ lower: 0.0, upper: 1.0e-20, }))
    false
  } catch {
    _ => true
  }
  assert_true(rejected)
  assert_eq(exponentiate_interval({ lower: 0.0, upper: 0.0, }).lower, 1.0)
}

///|
test "identical effects give exact zero heterogeneity with mixed weights" {
  for direction in [true, false] {
    let s = Array::makei(512, i => {
      study(
        i.to_string(),
        1.0e9,
        if (i < 256) == direction {
          1.0e-12
        } else {
          3.0e-12
        },
      )
    })
    assert_eq(fixed(s).estimate(), 1.0e9)
    assert_eq(heterogeneity(s).q(), 0.0)
    assert_eq(tau_pm(s), 0.0)
    assert_eq(tau_dl(s), 0.0)
  }
}

///|
test "Q and diagnostics agree even when the exact mean falls between doubles" {
  let s = [study("a", 1.0e16, 100.0), study("b", 1.0e16 + 2.0, 100.0)]
  let rows = summarize_studies(s, model=Fixed, inference=Normal)
  assert_true((fixed(s).residual_q() - 0.02).abs() < 1.0e-14)
  assert_true((rows[0].residual + 0.1).abs() < 1.0e-14)
  assert_true((rows[1].residual - 0.1).abs() < 1.0e-14)
}

///|
test "DL denominator does not subtract two almost equal totals" {
  for v in [1.0e-12, 1.0e-15, 1.0e-18] {
    let s = [study("a", 0.0, v), study("b", 2.0, 1.0)]
    assert_true((tau_dl(s) - (3.0 - v) / 2.0).abs() < 1.0e-12)
  }
}

///|
test "PM satisfies the root equation across variance scales" {
  for v in [1.0, 1.0e50, 1.0e60, 1.0e200] {
    let p = random_pm([
      study("a", -2.0, 1.0),
      study("b", 2.0, 1.0),
      study("c", 0.0, v),
    ])
    assert_true((p.tau2() - 3.0).abs() < 1.0e-10)
    assert_true((p.residual_q() - 2.0).abs() < 1.0e-10)
  }
}

///|
test "between-group Q survives large within-group dispersion" {
  for d in [10.0, 1.0e8, 1.0e12] {
    let s = [
      study("a", -d, 1.0, group="A"),
      study("b", d, 1.0, group="A"),
      study("c", 1.0 - d, 1.0, group="B"),
      study("d", 1.0 + d, 1.0, group="B"),
    ]
    assert_true(
      (subgroups(s, model=Fixed, inference=Normal).between_q - 1.0).abs() <
      1.0e-12,
    )
  }
}

///|
test "REML compares the boundary with a better interior maximum" {
  let s = [
    study("a", -1.0, 0.01),
    study("b", -1.0, 0.01),
    study("c", 3.0, 1.0),
    study("d", 3.0, 1.0),
  ]
  let p = random_reml(s)
  assert_true((p.tau2() - 4.797254822540299).abs() < 1.0e-9)
  assert_true((p.estimate() - 0.8132869820229247).abs() < 1.0e-9)
  let fit = meta_regression(s, [[], [], [], []], [], inference=Normal)
  assert_true(fit.iterations > 0)
  assert_true((fit.predict([]).estimate - p.estimate()).abs() < 1.0e-10)
}

///|
test "exported study labels remain distinct after escaping or abbreviation" {
  assert_true(csv_text("=lab") != csv_text("'=lab"))
  assert_true(csv_text("'=lab") != csv_text("''=lab"))
  let svg = render_forest([
    study("Study 2", 0.1, 0.1),
    study("Long study name exceeding 24 characters", 0.7, 0.3),
  ])
  assert_true(svg.contains(">2. Study 2</text>"))
  assert_true(
    svg.contains("<title>Long study name exceeding 24 characters / </title>"),
  )
}

///|
test "a low-weight first row cannot determine the regression origin" {
  let outlier = study("outlier", 1.0e17, 1.0e40)
  let a = study("a", 1.0, 1.0)
  let b = study("b", 2.0, 1.0)
  let c = study("c", 3.0, 1.0)
  for s in [[outlier, a, b, c], [c, b, a, outlier]] {
    let fit = meta_regression(s, [[], [], [], []], [], inference=Normal)
    assert_true((fit.residual_q - 2.000001).abs() < 1.0e-10)
    assert_eq(fit.tau2, 0.0)
    assert_true((fit.predict([]).estimate - 2.0).abs() < 1.0e-12)
  }
}

///|
test "a negligible distant study does not erase a local half-ulp residual" {
  let s = [
    study("a", 1.0e16, 100.0),
    study("b", 1.0e16 + 2.0, 100.0),
    study("c", 0.0, 1.0e40),
  ]
  assert_true((fixed(s).residual_q() - 0.02000001).abs() < 1.0e-12)
}

///|
test "estimating REML variance alone needs no representable confidence endpoints" {
  let s = [study("a", 1.0e17, 1.0), study("b", 1.0e17, 1.0)]
  assert_eq(tau_reml(s), 0.0)
  assert_eq(random_reml(s).estimate(), 1.0e17)
}

///|
test "mixed signs retain a small regression intercept under row permutations" {
  let a = study("a", 1.0e20, 1.0e40)
  let b = study("b", 1.0, 1.0e40)
  let c = study("c", -1.0e20, 1.0e40)
  for s in [[a, b, c], [b, a, c], [a, c, b], [c, a, b], [c, b, a], [b, c, a]] {
    let fit = meta_regression(s, [[], [], []], [], inference=Normal)
    assert_true((fit.predict([]).estimate - 1.0 / 3.0).abs() < 1.0e-12)
  }
}

///|
test "REML keeps positive roots even if the objective change rounds away" {
  let a = 1.000000005
  let y = [study("a", -a, 1.0), study("b", 0.0, 1.0), study("c", a, 1.0)]
  assert_true((tau_reml(y) - (a * a - 1.0)).abs() < 1.0e-13)
  let d = (3.0 + 2.0e-9).sqrt()
  let z = [study("a", 0.0, 1.0), study("b", d, 2.0)]
  assert_true((tau_reml(z) - (d * d - 3.0) / 2.0).abs() < 1.0e-13)
}
