///|
test "validated study exposes exact independent summary" {
  let s = study("s1", 0.2, 0.04, group="a")
  assert_eq(s.id(), "s1")
  assert_eq(s.effect(), 0.2)
  assert_eq(s.variance(), 0.04)
  assert_eq(s.group(), "a")
}

///|
test "invalid study inputs fail explicitly" {
  let inputs = [
    ("", 0.1, 1.0),
    ("s", 0.0, 0.0),
    ("s", 0.0, -1.0),
    ("s", 1.0 / 0.0, 1.0),
    ("s", 0.0, 0.0 / 0.0),
  ]
  for (id, y, v) in inputs {
    let failed = try {
      ignore(study(id, y, v))
      false
    } catch {
      _ => true
    }
    assert_true(failed)
  }
}

///|
test "dataset rejects duplicate identifiers and cardinality" {
  let s = study("x", 0.0, 1.0)
  assert_true(
    try {
      validate_studies([s, s], 2)
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      validate_studies([s], 2)
      false
    } catch {
      _ => true
    },
  )
}

///|
test "required labels reject Unicode whitespace but preserve nonblank text" {
  for
    blank in ["\u{3000}", "\u{a0}", "\u{2003}", "\u{2028}", "\t\u{85}\u{2029} "] {
    assert_true(
      try {
        ignore(study(blank, 0.0, 1.0))
        false
      } catch {
        _ => true
      },
    )
    let s = Array::makei(4, i => {
      study(
        i.to_string(),
        i.to_double(),
        1.0,
        group=if i < 2 { blank } else { "B" },
      )
    })
    assert_true(
      try {
        ignore(subgroups(s))
        false
      } catch {
        _ => true
      },
    )
    assert_true(
      try {
        ignore(meta_regression(s, [[0.0], [1.0], [2.0], [3.0]], [blank]))
        false
      } catch {
        _ => true
      },
    )
    let name = blank + "A" + blank
    assert_eq(study(name, 1.0, 1.0).id(), name)
  }
}
