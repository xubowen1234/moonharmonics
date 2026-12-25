///|
test "zero solid angle ignores finite extremes but still validates samples" {
  for l in [0, 1, 2] {
    let dh = DriscollHealyGrid::new(l).unwrap()
    let v = Array::make(dh.size(), 1.0)
    let base = dh.analyze(v).unwrap()
    for j in 0..<dh.longitudes() {
      v[j] = 1.0e308
    }
    close(dh.analyze(v).unwrap().distance(base).unwrap(), 0.0, 0.0)
    v[0] = 0.0 / 0.0
    assert_true(rejected(dh.analyze(v)))
  }
}

///|
test "large finite projections agree with the constant field integral" {
  let c = 3.0e307
  let expected = (4.0 * @math.PI).sqrt()
  for l in [0, 1, 2] {
    let dh = DriscollHealyGrid::new(l).unwrap()
    let gl = SphereGrid::new(l).unwrap()
    close(gl.project(fn(_) { c }).unwrap().values()[0] / c, expected, 1.0e-13)
    close(dh.project(fn(_) { c }).unwrap().values()[0] / c, expected, 1.0e-13)
  }
  let acc = ProjectionAccumulator::new(0).unwrap()
  let n = Direction::new(0.0, 0.0).unwrap()
  acc.push(n, c, 4.0 * @math.PI).unwrap()
  close(acc.spectrum().unwrap().values()[0] / c, expected, 1.0e-14)
  assert_true(rejected(acc.push(n, 1.0e308, 4.0 * @math.PI)))
  assert_eq(acc.samples(), 1)
}

///|
test "an integral can be representable even when a pointwise square underflows" {
  let grid = SphereGrid::new(0).unwrap()
  let x = [1.0e-162]
  let expected = @math.scalbn(3.0, -1074)
  assert_true(expected > 0.0)
  close(grid.inner_product(x, x).unwrap(), expected, 0.0)
  close(
    Spectrum::zeros(0).unwrap().parseval_defect(grid, x).unwrap(),
    expected,
    0.0,
  )
}

///|
test "JSON degree must be integral before conversion to Double" {
  let decode = fn(d : String, coeff : String) {
    Spectrum::from_json_string(
      "{\"format\":\"moonharmonics-real-v1\",\"convention\":\"orthonormal-cs-l*l+l+m\",\"degre\\u0065\":\{d},\"coefficients\":\{coeff}}",
    )
  }
  for
    d in [
      "1.00000000000000001", "0.99999999999999999", "100000000000000001e-17",
    ] {
    assert_true(rejected(decode(d, "[1,2,3,4]")))
  }
  for d in ["1e-500", "-1e-500", "0.1e-99999999999999"] {
    assert_true(rejected(decode(d, "[1]")))
  }
  for d in ["1.0", "1.00e0", "1000e-3", "0.1E+1"] {
    assert_false(rejected(decode(d, "[1,2,3,4]")))
  }
  for d in ["-0", "0.00e-500"] {
    assert_false(rejected(decode(d, "[1]")))
  }
}

///|
test "decay operators avoid losing representable results to intermediate gains" {
  let s = Spectrum::new(1, [7.0, 0.0, 1.0e308, 0.0]).unwrap()
  close(s.screened_poisson(1.0e308).unwrap().values()[2], 0.5, 1.0e-14)
  let heat = s.heat(400.0).unwrap()
  close(heat.values()[2] / 1.0e-40, 3.667874584177687, 1.0e-13)
  close(heat.values()[0], 7.0, 0.0)
  close(s.heat(1.0e308).unwrap().values()[2], 0.0, 0.0)
}

///|
test "near-pole gradients retain both polar and azimuthal derivatives" {
  let d = Direction::new(1.0e-200, 0.0).unwrap()
  let a = Spectrum::new(1, [0.0, 0.0, 1.0e200, 0.0]).unwrap()
  let (x, _, _) = a.gradient(d).unwrap().components()
  close(x, -(3.0 / (4.0 * @math.PI)).sqrt(), 1.0e-14)
  let b = Spectrum::zeros(2).unwrap().with_coefficient(2, -2, 1.0e200).unwrap()
  let (_, y, _) = b.gradient(d).unwrap().components()
  close(y, (15.0 / (4.0 * @math.PI)).sqrt(), 1.0e-14)
}

///|
test "rotations keep signed small angles and the high-order large-angle phase" {
  let s = Spectrum::zeros(64).unwrap().with_coefficient(64, 64, 1.0).unwrap()
  let rot = s.rotate_z(1.0e12).unwrap()
  close(rot.coefficient(64, -64).unwrap(), 0.9481234611087785, 3.0e-14)
  close(rot.rotate_z(-1.0e12).unwrap().distance(s).unwrap(), 0.0, 3.0e-14)
  let tiny = s.rotate_z(-1.0e-16).unwrap()
  close(tiny.coefficient(64, -64).unwrap() / 1.0e-16, -64.0, 1.0e-13)
}

///|
test "near-pole diagonal powers are applied to coefficients before underflow" {
  // Y(3,-3) = -sqrt(35/(32*pi))*sin(theta)^3*sin(3*phi).
  let s = Spectrum::zeros(3).unwrap().with_coefficient(3, -3, 1.0e300).unwrap()
  let d = Direction::new(1.0e-170, @math.PI / 6.0).unwrap()
  let k = -(35.0 / (32.0 * @math.PI)).sqrt()
  close(s.evaluate(d).unwrap() / 1.0e-210, k, 1.0e-14)
  let (_, gy, _) = s
    .gradient(Direction::new(1.0e-170, 0.0).unwrap())
    .unwrap()
    .components()
  close(gy / 1.0e-40, 3.0 * k, 1.0e-14)
  let (gx, _, _) = s.gradient(d).unwrap().components()
  close(gx / 1.0e-40, 3.0 * k * @math.cos(@math.PI / 6.0), 1.0e-14)
  let encoded = encode_direction(3, d, 1.0e300).unwrap()
  close(encoded.coefficient(3, -3).unwrap() / 1.0e-210, k, 1.0e-14)
  let acc = ProjectionAccumulator::new(3).unwrap()
  acc.push(d, 1.0e300, 1.0).unwrap()
  close(
    acc.spectrum().unwrap().coefficient(3, -3).unwrap() / 1.0e-210,
    k,
    1.0e-14,
  )
}

///|
test "the exact south pole has no longitude-dependent components" {
  let d = Direction::new(@math.PI, 0.0).unwrap()
  let opposite = Direction::new(@math.PI, @math.PI).unwrap()
  close(d.distance(opposite), 0.0, 0.0)
  let s = Spectrum::new(1, [0.0, 0.0, 0.0, 1.0e200]).unwrap()
  close(s.evaluate(d).unwrap(), 0.0, 0.0)
  close(s.evaluate(opposite).unwrap(), 0.0, 0.0)
  close(real_harmonic(1, 1, d).unwrap(), 0.0, 0.0)
}

///|
test "normalization can lift a subnormal polar power back into range" {
  // P_l''(1) = (l+2)! / (8*(l-2)!). For l=64, m=2 the real basis
  // is ~2355.612454237455 * theta^2, or 477 units of 2^(-1074).
  let pole = Direction::new(1.0e-162, 0.0).unwrap()
  close(real_harmonic(64, 2, pole).unwrap(), @math.scalbn(477.0, -1074), 0.0)
  let field = Spectrum::zeros(64)
    .unwrap()
    .with_coefficient(64, 2, 1.0e308)
    .unwrap()
  close(field.evaluate(pole).unwrap() / 1.0e-13, 2.355612454237455, 2.0e-12)
}

///|
test "crossing the prime meridian preserves small signed longitudes" {
  let origin = Direction::new(@math.PI / 2.0, 0.0).unwrap()
  for phi in [-1.0e-100, -1.0e-17, -1.0e-16, -1.0e-15, 1.0e-16] {
    let direction = Direction::new(origin.theta(), phi).unwrap()
    let cartesian = Direction::from_cartesian(1.0, phi, 0.0).unwrap()
    for d in [direction, cartesian] {
      assert_true(d.phi() >= 0.0 && d.phi() < 2.0 * @math.PI)
      let (_, y, _) = d.cartesian()
      close(y / phi, 1.0, 1.0e-14)
      close(d.distance(origin) / phi.abs(), 1.0, 1.0e-14)
      close(
        real_harmonic(1, -1, d).unwrap() / phi,
        -(3.0 / (4.0 * @math.PI)).sqrt(),
        1.0e-14,
      )
    }
  }
  for turn in [2.0 * @math.PI, -2.0 * @math.PI] {
    close(
      Direction::new(origin.theta(), turn).unwrap().distance(origin),
      0.0,
      0.0,
    )
  }
}
