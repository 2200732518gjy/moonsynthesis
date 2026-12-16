///|
test "protocol strict decoding and model defaults" {
  let good = "{\"version\":1,\"model\":\"fixed\",\"studies\":[{\"id\":\"a\",\"effect\":1,\"variance\":1},{\"id\":\"b\",\"effect\":2,\"variance\":1}]}"
  let r = parse_request(good)
  assert_true(r.model == Fixed)
  assert_true(r.inference == Normal)
  assert_eq(r.outputs[0], "summary")
  let bad = [
    "{}",
    "[]",
    "{\"version\":1,\"version\":1}",
    good.replace(old="\"version\":1", new="\"version\":1,\"typo\":true"),
    good.replace(old="\"variance\":1", new="\"variance\":null"),
    good.replace(old="\"version\":1", new="\"version\":1.5"),
  ]
  for text in bad {
    let rejected = try {
      ignore(parse_request(text))
      false
    } catch {
      _ => true
    }
    assert_true(rejected)
  }
}

///|
test "v1 JSON nesting is bounded consistently across parser versions" {
  let within = "{\"deep\":" +
    String::make(15, '[') +
    "0" +
    String::make(15, ']') +
    "}"
  let within_error = try {
    ignore(parse_request(within))
    "accepted"
  } catch {
    Invalid(message) => message
  }
  assert_eq(within_error, "unknown field: deep")

  let beyond = "{\"deep\":" +
    String::make(16, '[') +
    "0" +
    String::make(16, ']') +
    "}"
  let beyond_error = try {
    ignore(parse_request(beyond))
    "accepted"
  } catch {
    Invalid(message) => message
  }
  assert_eq(beyond_error, "invalid JSON, duplicate key, or excessive nesting")

  let string_delimiters = "\"" +
    String::make(17, '[') +
    String::make(17, ']') +
    "\""
  ignore(parse_bounded_json(string_delimiters))

  let duplicate = try {
    ignore(parse_bounded_json("{\"key\":1,\"key\":2}"))
    "accepted"
  } catch {
    Invalid(message) => message
  }
  assert_eq(duplicate, "invalid JSON, duplicate key, or excessive nesting")
}

///|
test "integer fields must be integral before conversion to Double" {
  for
    text in [
      "1.00000000000000000001", "0.99999999999999999", "99999999.000000001", "1e-999",
      "-1e-999",
    ] {
    let rejected = try {
      ignore(count_value(parse_bounded_json(text), "n"))
      false
    } catch {
      _ => true
    }
    assert_true(rejected)
  }
  for text in ["1", "1.0", "100e-2", "0.010e+2"] {
    assert_eq(count_value(parse_bounded_json(text), "n"), 1)
  }
  assert_eq(count_value(parse_bounded_json("-0.0e-1000"), "n"), 0)
  assert_eq(count_value(parse_bounded_json("1e8"), "n"), 100000000)
  assert_true(
    try {
      ignore(number_value(parse_bounded_json("1e-999"), "effect"))
      false
    } catch {
      _ => true
    },
  )
}
