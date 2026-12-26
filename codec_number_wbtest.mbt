///|
fn decimal_spectrum(degree : String, values : String) -> String {
  "{\"format\":\"moonharmonics-real-v1\",\"convention\":\"orthonormal-cs-l*l+l+m\",\"degree\":\{degree},\"coefficients\":[\{values}]}"
}

///|
fn decode_decimal(
  text : String,
  raw : Bool,
) -> Result[Spectrum, HarmonicError] raise {
  if raw {
    Spectrum::from_json(@json.parse(text, preserve_number_repr=true))
  } else {
    Spectrum::from_json_string(text)
  }
}

///|
test "JSON compensating positive exponent preserves coefficient magnitude" {
  let text = decimal_spectrum(
    "0",
    "-0." + String::make(99999, '0') + "1E+100001",
  )
  assert_eq(decode_decimal(text, false).unwrap().values()[0], -10.0)
}

///|
test "JSON raw coefficient overrides exponent-clipped double" {
  let text = decimal_spectrum("0", "0." + String::make(99999, '0') + "1e100002")
  assert_eq(decode_decimal(text, true).unwrap().values()[0], 100.0)
}

///|
test "JSON exponent clipping cannot turn degree 100 into degree 1" {
  let text = decimal_spectrum(
    "0." + String::make(99999, '0') + "1e100002",
    "1,2,3,4",
  )
  for raw in [false, true] {
    assert_true(rejected(decode_decimal(text, raw)))
  }
}

///|
test "JSON exponent clipping cannot turn overflowing coefficients into finite ones" {
  let text = decimal_spectrum("0", "0." + String::make(99999, '0') + "1e100309")
  for raw in [true, false] {
    assert_true(rejected(decode_decimal(text, raw)))
  }
}

///|
test "JSON both directions of cancellation preserve integral degree and finite extremes" {
  let zeros = String::make(120000, '0')
  let values = "17976931348623157" +
    zeros +
    "e-119708,-0." +
    zeros +
    "5e119677,1" +
    zeros +
    "e-120000,0"
  for degree in ["0." + zeros + "10e120001", "1" + zeros + "e-120000"] {
    let text = decimal_spectrum(degree, values)
    for raw in [false, true] {
      let s = decode_decimal(text, raw).unwrap()
      assert_eq(s.degree(), 1)
      assert_eq(s.values(), [1.7976931348623157e308, -0x1.0p-1074, 1.0, 0.0])
    }
  }
}

///|
test "JSON degree rejects fractional tails and nonzero underflow before rounding" {
  let zeros = String::make(110000, '0')
  for raw in [true, false] {
    let fractional = decimal_spectrum("1." + zeros + "1", "1,2,3,4")
    assert_true(rejected(decode_decimal(fractional, raw)))
    let tiny = decimal_spectrum("1e-" + String::make(1000, '9'), "0")
    assert_true(rejected(decode_decimal(tiny, raw)))
  }
}

///|
test "JSON long exponent digits keep leading zeros and saturate only beyond cancellation" {
  let zeros = String::make(100000, '0')
  let huge = String::make(1000, '9')
  let text = decimal_spectrum(
    "10E-" + zeros + "1",
    "1e+" + zeros + "2,1e-" + huge + ",-0e+" + huge + ",0",
  )
  for raw in [true, false] {
    let values = decode_decimal(text, raw).unwrap().values()
    assert_eq(values, [100.0, 0.0, 0.0, 0.0])
    assert_eq(values[2].reinterpret_as_int64(), (-0.0).reinterpret_as_int64())
    assert_true(
      rejected(decode_decimal(decimal_spectrum("0", "1e" + huge), raw)),
    )
  }
}

///|
test "JSON long mantissa preserves ties to even and a distant sticky digit" {
  let tie = "1.00000000000000011102230246251565404236316680908203125" +
    String::make(100000, '0')
  for raw in [false, true] {
    let text = decimal_spectrum("1", tie + "," + tie + "1,-" + tie + "1,0")
    assert_eq(decode_decimal(text, raw).unwrap().values(), [
      1.0, 1.0000000000000002, -1.0000000000000002, 0.0,
    ])
  }
}

///|
test "JSON supplied raw tokens must be numbers with strict JSON grammar" {
  for
    invalid in [
      "", "-", "+0", "00", "1.", ".0", "0e-", "0 0", "0\n", "NaN", "[0]",
    ] {
    let forged = Json::number(0.0, repr=invalid)
    let zero = Json::number(0.0)
    for (degree, coefficient) in [(forged, zero), (zero, forged)] {
      let value = Json::object({
        "format": Json::string("moonharmonics-real-v1"),
        "convention": Json::string("orthonormal-cs-l*l+l+m"),
        "degree": degree,
        "coefficients": Json::array([coefficient]),
      })
      assert_true(rejected(Spectrum::from_json(value)))
    }
  }
}

///|
test "JSON long decimal degree respects the actual upper boundary and shape" {
  let prefix = "0." + String::make(99999, '0')
  let values = Array::make(4225, "0").join(",")
  for raw in [false, true] {
    let at_limit = decimal_spectrum(prefix + "64e100001", values)
    assert_eq(decode_decimal(at_limit, raw).unwrap().degree(), 64)
    for d in [prefix + "65e100001", "-" + prefix + "1e100000"] {
      assert_true(
        decode_decimal(decimal_spectrum(d, values), raw) is Err(InvalidInput(_)),
      )
    }
    let wrong_shape = decimal_spectrum(prefix + "1e100001", "0")
    assert_true(decode_decimal(wrong_shape, raw) is Err(ShapeMismatch(121, 1)))
  }
}

///|
test "JSON exponent cancellation respects binary64 rounding at both extremes" {
  let prefix = "0." + String::make(119999, '0')
  let values = prefix +
    "17976931348623158e120308,-" +
    prefix +
    "2e119676," +
    prefix +
    "3e119676,-" +
    prefix +
    "1e120000"
  for raw in [false, true] {
    let v = decode_decimal(decimal_spectrum("1", values), raw).unwrap().values()
    assert_eq(v, [1.7976931348623157e308, -0.0, 0x1.0p-1074, -1.0])
    assert_eq(v[1].reinterpret_as_int64(), (-0.0).reinterpret_as_int64())
    let overflow = decimal_spectrum(
      "0",
      "-" + prefix + "17976931348623159e120308",
    )
    assert_true(rejected(decode_decimal(overflow, raw)))
  }
}

///|
test "JSON long literals cannot repair invalid syntax or change quoted text" {
  let zeros = String::make(2000, '0')
  for
    token in [
      "0" + zeros,
      "1." + zeros + "e+",
      "1e-" + zeros + ".2",
      "1." + zeros + "-2",
      "\"1." + zeros + "\"",
    ] {
    assert_true(
      rejected(Spectrum::from_json_string(decimal_spectrum("0", token))),
    )
  }
  let escaped = decimal_spectrum("-0e" + zeros, "1" + zeros + "e-2000").replace(
    old="degree",
    new="degr\\u0065e",
  )
  assert_eq(Spectrum::from_json_string(escaped).unwrap().values(), [1.0])
}

///|
test "JSON input size is checked before compacting long numbers" {
  let n = 2_000_000 - decimal_spectrum("0", "0.1e0000000").length()
  let token = "0." + String::make(n, '0') + "1e\{n+3}"
  let text = decimal_spectrum("0", token)
  assert_eq(text.length(), 2_000_000)
  assert_eq(Spectrum::from_json_string(text).unwrap().values(), [100.0])
  assert_true(rejected(Spectrum::from_json_string(text + " ")))
}

///|
test "JSON 768-digit binary64 midpoint retains its final digit and sticky tail" {
  // The midpoint above the smallest normal is (2^53+1) * 2^-1075.
  let a = @bigint.BigInt::from_int64(9007199254740993L)
  let b = @bigint.BigInt::from_int(5).pow(@bigint.BigInt::from_int(1075))
  let tie = (a * b).to_string() + String::make(2000, '0')
  let text = decimal_spectrum("0", tie + "e-3075")
  let above = decimal_spectrum("0", tie + "1e-3076")
  for raw in [false, true] {
    assert_eq(decode_decimal(text, raw).unwrap().values()[0], 0x1.0p-1022)
    assert_eq(
      decode_decimal(above, raw).unwrap().values()[0],
      0x1.0000000000001p-1022,
    )
  }
}

///|
test "JSON dense long integer may round to one but is not an integral degree" {
  let digits = String::make(120000, '9')
  let almost_one = digits + "e-120000"
  for raw in [false, true] {
    let text = decimal_spectrum("0", almost_one)
    assert_eq(decode_decimal(text, raw).unwrap().values(), [1.0])
    let bad = decimal_spectrum(almost_one, "1,2,3,4")
    assert_true(rejected(decode_decimal(bad, raw)))
  }
  let overflow = decimal_spectrum("0", digits + "e-800")
  assert_true(rejected(Spectrum::from_json_string(overflow)))
}
