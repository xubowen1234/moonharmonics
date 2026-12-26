///|
/// Independently evaluated from the differentiated Legendre polynomial
/// (120 decimal digits), then rounded once to binary64.
test "normalized Legendre rows recover after subnormal diagonals at both poles" {
  for sign in [1.0, -1.0] {
    let p = normalized_legendre(64, sign * 0.9999999999999996).unwrap()
    assert_eq(p[index_of(64, 43)], -sign * 2.3076689005e-313)
    assert_eq(p[index_of(64, 44)], 3.72e-321)
    assert_eq(p[index_of(64, -43)], 0.0)
    let q = normalized_legendre(64, sign * 0.9999999999999997).unwrap()
    assert_eq(q[index_of(64, 44)], 0x1.0p-1074)
  }
}

///|
fn check_dipole(
  d : Direction,
  m : Int32,
  a : Double,
  expected : Double,
) -> Unit raise {
  let f = Spectrum::zeros(1).unwrap().with_coefficient(1, m, a).unwrap()
  let enc = encode_direction(1, d, a).unwrap()
  let acc = ProjectionAccumulator::new(1).unwrap()
  acc.push(d, a, 1.0).unwrap()
  for
    v in [
      f.evaluate(d).unwrap(),
      enc.coefficient(1, m).unwrap(),
      acc.spectrum().unwrap().coefficient(1, m).unwrap(),
    ] {
    close(v / expected, 1.0, 1.0e-13)
  }
}

///|
test "two tiny transverse coordinates retain their lengths in all weighted paths" {
  let u = 0x1.0p-1074
  let k = (3.0 / (4.0 * @math.PI)).sqrt()
  for sign in [1.0, -1.0] {
    for (t, z) in [(u, 1.0), (0x1.0p-74, 0x1.0p1000)] {
      let d = Direction::from_cartesian(t, -t, sign * z).unwrap()
      let (x, y, _) = d.cartesian()
      assert_eq(x, u)
      assert_eq(y, -u)
      check_dipole(d, 1, 1.25, -u)
      check_dipole(d, -1, 1.25, u)
      check_dipole(d, 1, 1.0e308, -k * (1.0e308 * u))
      check_dipole(d, -1, 1.0e308, k * (1.0e308 * u))
      let f = Spectrum::zeros(1)
        .unwrap()
        .with_coefficient(1, 0, 1.0e308)
        .unwrap()
      let (gx, gy, _) = f.gradient(d).unwrap().components()
      close(gx / (-sign * k * (1.0e308 * u)), 1.0, 1.0e-13)
      close(gy / (sign * k * (1.0e308 * u)), 1.0, 1.0e-13)
    }
  }
}

///|
test "Cartesian scale ratios are not rounded to zero before applying a coefficient" {
  let t = 0x1.0p-120
  let h = 0x1.0p1000
  let k = (3.0 / (4.0 * @math.PI)).sqrt()
  for
    (x, y, z, m) in [(t, h, h, 1), (h, -t, h, -1), (h, h, -t, 0), (t, t, -h, 1)] {
    let d = Direction::from_cartesian(x, y, z).unwrap()
    let r = if y == t { 1.0 } else { 2.0.sqrt() }
    let expected = (if m == -1 { k } else { -k }) * t / r
    check_dipole(d, m, h, expected)
  }
}

///|
test "high degree sectoral coefficients follow the half angle identity near a quarter turn" {
  for l in [20, 43, 60, 64] {
    let a = @math.scalbn(1.0, l - 1)
    for m in [l, -l] {
      let f = Spectrum::zeros(l).unwrap().with_coefficient(l, m, a).unwrap()
      for b in [1.49, @math.PI / 2.0, -1.58] {
        let c = if b == @math.PI / 2.0 { 0.0 } else { @math.cos(b) }
        let mut p = 0.5
        let mut q = 0.5
        for _ in 0..<l {
          p *= 1.0 + c
          q *= 1.0 - c
        }
        let expected = if (l % 2 == 0) == (m > 0) { p + q } else { p - q }
        let actual = f.rotate_y(b).unwrap().coefficient(l, m).unwrap()
        close(actual, expected, expected.abs() * 1.0e-12)
      }
    }
  }
}

///|
test "direction rotation preserves extreme ratios before projection" {
  let k = (3.0 / (4.0 * @math.PI)).sqrt()
  for (t, h) in [(0x1.0p-120, 0x1.0p1000), (1.0e-200, 1.0e200)] {
    let d = Direction::from_cartesian(t, h, 0.0).unwrap()
    let rotated = d.rotate_zyz(0.0, @math.PI / 2.0, 0.0).unwrap()
    check_dipole(d.rotate_zyz(0.0, 0.0, 0.0).unwrap(), 1, h, -k * t)
    check_dipole(rotated, 0, h, -k * t)
    check_dipole(
      rotated.rotate_zyz(0.0, -@math.PI / 2.0, 0.0).unwrap(),
      1,
      h,
      -k * t,
    )
    let twice = Direction::from_cartesian(t, 1.0, h).unwrap()
    check_dipole(
      twice.rotate_zyz(@math.PI / 2.0, 0.0, 0.0).unwrap(),
      -1,
      h,
      -k * t,
    )
  }
}

///|
test "zonal gradient retains mixed tiny Cartesian products" {
  let k = (3.0 / (4.0 * @math.PI)).sqrt()
  for t in [1.0e-120, 1.0e-160, 1.0e-200, -1.0e-200] {
    let f = Spectrum::new(1, [0.0, 0.0, 1.0 / t, 0.0]).unwrap()
    let d = Direction::from_cartesian(t, 1.0, t).unwrap()
    let (x, y, _) = f.gradient(d).unwrap().components()
    close(x / t, -k, 1.0e-13)
    close(y, -k, 1.0e-13)
    let e = Direction::from_cartesian(1.0, t, t).unwrap()
    let (_, v, _) = f.gradient(e).unwrap().components()
    close(v / t, -k, 1.0e-13)
  }
}

///|
/// At theta=2^-687 the cubic sine contributes 2^-2061. With an
/// amplitude of 2^1000 the remaining multiplier is 2^13 ulps of zero.
test "large amplitude headroom does not erase representable cubic tails" {
  let u = 0x1.0p-1074
  let a = 0x1.0p1000
  let angle = 0x1.0p-687
  let d = Direction::new(angle, 0.0).unwrap()
  let f = Spectrum::zeros(3).unwrap().with_coefficient(3, 3, a).unwrap()
  let g = Spectrum::zeros(4).unwrap().with_coefficient(4, 4, a).unwrap()
  let z = Spectrum::zeros(3).unwrap().with_coefficient(3, 0, a).unwrap()
  // -sqrt(35/(32*pi)), 4*sqrt(315/(256*pi)) and -sqrt(10)/4.
  for (h, sign) in [(angle, 1.0), (-angle, -1.0)] {
    let v = z.rotate_y(h).unwrap().coefficient(3, 3).unwrap()
    assert_eq(v / u, -sign * 6476.0)
  }
  // Also check interior m=3 using -sqrt(2*(l+3)!/(l-3)!)/48.
  for
    (l, expected) in [
      (4, -17135.0),
      (5, -34270.0),
      (14, -720477.0),
      (64, -64697255.0),
    ] {
    let band = Spectrum::zeros(l).unwrap().with_coefficient(l, 0, a).unwrap()
    assert_eq(
      band.rotate_y(angle).unwrap().coefficient(l, 3).unwrap() / u,
      expected,
    )
  }
  let (gx, _, _) = g.gradient(d).unwrap().components()
  assert_eq(gx / u, 20507.0)
  assert_eq(f.evaluate(d).unwrap() / u, -4834.0)
  assert_eq(
    f.evaluate(d).unwrap(),
    encode_direction(3, d, a).unwrap().coefficient(3, 3).unwrap(),
  )
}

///|
test "streamed samples and merged chunks retain subnormal directional contributions" {
  let u = 0x1.0p-1074
  let d = Direction::from_cartesian(u, 0.0, 1.0).unwrap()
  let p = ProjectionAccumulator::new(1).unwrap()
  let q = ProjectionAccumulator::new(1).unwrap()
  for _ in 0..<1024 {
    p.push(d, 1024.0, 1.0 / 1024.0).unwrap()
  }
  q.push(d, 1024.0, 1.0 / 1024.0).unwrap()
  for _ in 0..<10 {
    q.merge(q).unwrap()
  }
  for out in [p, q] {
    assert_eq(out.weight(), 1.0)
    assert_eq(out.samples(), 1024)
    assert_eq(out.spectrum().unwrap().coefficient(1, 1).unwrap() / u, -500.0)
    assert_eq(
      out.spectrum().unwrap().values(),
      encode_direction(1, d, 1024.0).unwrap().values(),
    )
  }
}

///|
test "near-pole tangential derivatives preserve weak Cartesian cross terms" {
  let k = (3.0 / (4.0 * @math.PI)).sqrt()
  for (d, amp) in [(1.0e-9, 1.0e18), (1.0e-150, 1.0e300)] {
    for sign in [1.0, -1.0] {
      let p = Direction::from_cartesian(d, -d, sign).unwrap()
      for m in [1, -1] {
        let f = Spectrum::zeros(1).unwrap().with_coefficient(1, m, amp).unwrap()
        let (x, y, _) = f.gradient(p).unwrap().components()
        let weak = if m == 1 { y } else { x }
        close(weak, -k, 1.0e-13)
      }
      // R_21 = -sqrt(15/(4*pi))*x*z; the projection removes twice
      // the field value in the radial direction for a quadratic.
      let f = Spectrum::zeros(2).unwrap().with_coefficient(2, 1, amp).unwrap()
      let (_, y, _) = f.gradient(p).unwrap().components()
      close(y, -sign * 2.0 * 5.0.sqrt() * k, 1.0e-13)
    }
  }
}
