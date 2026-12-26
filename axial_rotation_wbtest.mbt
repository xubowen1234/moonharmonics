///|
test "rotating an exact longitude must not introduce a fourth-order cosine" {
  let grid = SphereGrid::oversampled(4, 5, 16).unwrap()
  let p = grid.direction(33).unwrap()
  let direct = grid.direction(37).unwrap()
  let q = p.rotate_zyz(@math.PI / 2.0, 0.0, 0.0).unwrap()
  assert_eq(q.cartesian(), direct.cartesian())
  let f = Spectrum::zeros(4)
    .unwrap()
    .with_coefficient(4, 4, 0x1.0p60)
    .unwrap()
    .with_coefficient(0, 0, (4.0 * @math.PI).sqrt())
    .unwrap()
  assert_true((f.evaluate(direct).unwrap() - 1.0).abs() < 1.0e-14)
  assert_eq(f.evaluate(q).unwrap(), f.evaluate(direct).unwrap())
}

///|
test "rotating the direction must agree with an exact component permutation" {
  let u = 0x1.0p-1074
  let z = 0x1.fffffffffffffp1023
  let p = Direction::from_cartesian(u, 0.0, z).unwrap()
  let q = p.rotate_zyz(@math.PI / 2.0, 0.0, 0.0).unwrap()
  let direct = Direction::from_cartesian(0.0, u, z).unwrap()
  let f = Spectrum::zeros(64)
    .unwrap()
    .with_coefficient(64, 1, 0x1.0p1023)
    .unwrap()
  let g = f.rotate_z(@math.PI / 2.0).unwrap()
  assert_eq(f.evaluate(p).unwrap() / u, -73.0)
  assert_eq(g.evaluate(direct).unwrap() / u, -73.0)
  assert_eq(g.evaluate(q).unwrap() / u, -73.0)
}

///|
test "opposite Z angles cancel before any overflowing intermediate" {
  let m = 0x1.fffffffffffffp1023
  let f = Spectrum::new(1, [0.0, m, 0.0, m]).unwrap()
  let p = Direction::new(@math.PI / 2.0, @math.PI / 8.0).unwrap()
  let axis = Direction::from_cartesian(1.0, 0.0, 0.0).unwrap()
  for angle in [@math.PI / 4.0, -0.793, @math.PI] {
    let r = f.rotate_zyz(angle, 0.0, -angle).unwrap()
    assert_eq(r.evaluate(axis).unwrap(), f.evaluate(axis).unwrap())
    let q = p.rotate_zyz(angle, 0.0, -angle).unwrap()
    assert_eq(q.grid_count, p.grid_count)
    assert_eq(q.cartesian(), p.cartesian())
  }
}

///|
test "odd longitude counts preserve rational nodes through repeated turns and reflections" {
  let p = SphereGrid::oversampled(4, 5, 15).unwrap().direction(31).unwrap()
  let direct = SphereGrid::oversampled(4, 5, 60)
    .unwrap()
    .direction(139)
    .unwrap()
  let q = p.rotate_zyz(@math.PI / 4.0, 0.0, @math.PI / 4.0).unwrap()
  assert_true(q.distance(direct) < 1.0e-15)
  assert_eq(q.grid_index, 19)
  assert_eq(q.grid_count, 60)
  let mut r = q
  for _ in 0..<256 {
    r = r.rotate_zyz(-@math.PI / 128.0, 0.0, 0.0).unwrap()
  }
  assert_eq(r.grid_count, 3840)
  assert_true(r.distance(direct) < 1.0e-15)
  let s = p.rotate_zyz(0.731, -@math.PI, 0.731).unwrap()
  let (x, y, z) = p.cartesian()
  assert_eq(s.cartesian(), (-x, y, -z))
  assert_eq(s.grid_index, 13)
  assert_eq(s.grid_count, 30)
}

///|
test "quarter turns swap deferred azimuth exponents without snapping adjacent angles" {
  let p = Direction::from_cartesian(0x1.0p-1074, 0x1.fffffffffffffp1023, 1.0).unwrap()
  let q = p.rotate_zyz(0.0, @math.PI, @math.PI / 2.0).unwrap()
  assert_eq(q.sp_exp, p.cp_exp)
  assert_eq(q.sp, p.cp)
  assert_eq(q.cp, p.sp)
  let axis = Direction::from_cartesian(1.0, 0.0, 0.0).unwrap()
  let near = axis.rotate_zyz(@math.PI / 2.0 + 0x1.0p-52, 0.0, 0.0).unwrap()
  let (x, _, _) = near.cartesian()
  assert_true(x < 0.0)
}

///|
test "roundtrip Y permutation keeps a tiny Cartesian component" {
  let u = 0x1.0p-1074
  let z = 0x1.fffffffffffffp1023
  let p = Direction::from_cartesian(u, 0.0, z).unwrap()
  let f = Spectrum::zeros(64)
    .unwrap()
    .with_coefficient(64, 1, 0x1.0p1023)
    .unwrap()
  let q = p
    .rotate_zyz(0.0, @math.PI / 2.0, 0.0)
    .unwrap()
    .rotate_zyz(0.0, -@math.PI / 2.0, 0.0)
    .unwrap()
  assert_eq(f.evaluate(q).unwrap() / u, -73.0)
}

///|
test "oblique Z turn acts before rounding the transverse radius" {
  let u = 0x1.0p-1074
  let z = 0x1.fffffffffffffp1023
  let p = Direction::from_cartesian(u, 0.0, z).unwrap()
  let f = Spectrum::zeros(64)
    .unwrap()
    .with_coefficient(64, 1, 0x1.0p1023)
    .unwrap()
  let q = p.rotate_zyz(@math.PI / 4.0, 0.0, 0.0).unwrap()
  // -sqrt(129*64*65/(8*pi))*cos(pi/4)/2 rounds to -52.
  assert_eq(f.evaluate(q).unwrap() / u, -52.0)
}

///|
test "Cartesian octants and axial ZYZ intermediates retain exact nodal phases" {
  let f = Spectrum::zeros(4)
    .unwrap()
    .with_coefficient(4, 4, 0x1.0p60)
    .unwrap()
    .with_coefficient(0, 0, (4.0 * @math.PI).sqrt())
    .unwrap()
  let step = @math.PI / 8.0
  let north = Direction::from_cartesian(0.0, 0.0, 1.0).unwrap()
  for i in 0..<8 {
    let x = [1.0, 1.0, 0.0, -1.0, -1.0, -1.0, 0.0, 1.0][i]
    let y = [0.0, 1.0, 1.0, 1.0, 0.0, -1.0, -1.0, -1.0][i]
    let p = Direction::from_cartesian(x, y, 0.0).unwrap()
    let a = (2 * i + 1).to_double() * step
    let exact = Direction::new(@math.PI / 2.0, a).unwrap()
    let q = p.rotate_zyz(step, 0.0, 0.0).unwrap()
    let r = north.rotate_zyz(a, @math.PI / 2.0, 0.0).unwrap()
    for node in [q, r] {
      assert_true(node.distance(exact) < 1.0e-15)
      assert_eq(f.evaluate(node).unwrap(), f.evaluate(exact).unwrap())
    }
  }
}

///|
test "high-degree weak columns agree with the binomial endpoint and the inverse transpose" {
  for l in [43, 59, 62, 64] {
    let amp = 0x1.0p60
    let sign = if l % 2 == 0 { 1 } else { -1 }
    let m = sign * (l - 2)
    let source = Spectrum::zeros(l)
      .unwrap()
      .with_coefficient(l, sign * l, amp)
      .unwrap()
    let expected = @math.scalbn(amp, 1 - l) *
      (l * (2 * l - 1)).to_double().sqrt()
    let dual = Spectrum::zeros(l).unwrap().with_coefficient(l, m, amp).unwrap()
    for b in [@math.PI / 2.0, -@math.PI / 2.0] {
      let r = source.rotate_y(b).unwrap().coefficient(l, m).unwrap()
      let q = dual
        .rotate_zyz(0.0, -b, 0.0)
        .unwrap()
        .coefficient(l, sign * l)
        .unwrap()
      close(r / expected, 1.0, 1.0e-13)
      close(q / expected, 1.0, 1.0e-13)
    }
  }
}

///|
test "ZYZ may leave the Double range between two representable endpoints" {
  let a = @math.PI / 4.0
  let t = 1.4e308
  let u = 0x1.0p-1074
  let p = Spectrum::new(1, [u, -t, 0.0, t]).unwrap()
  // Rz first produces sqrt(2)*t, then Ry splits it into two t's.
  let q = p.rotate_zyz(0.0, a, a).unwrap()
  let back = q.rotate_zyz(-a, -a, 0.0).unwrap()
  for i in 0..<4 {
    if i == 0 {
      assert_eq(q.values()[i], u)
      assert_eq(back.values()[i], u)
    } else {
      close(q.values()[i] / t, [0.0, 0.0, 1.0, 1.0][i], 1.0e-14)
      close(back.values()[i] / t, p.values()[i] / t, 1.0e-14)
    }
  }
  // Within the same band a quarter turn maps the tiny z into x unchanged.
  let mixed = Spectrum::new(1, [0.0, -t, u, 0.0]).unwrap()
  let turned = mixed.rotate_zyz(0.0, 2.0 * a, 2.0 * a).unwrap()
  assert_eq(turned.values(), [0.0, 0.0, t, -u])
  // The final x exceeds the finite range. This must still be an error.
  assert_true(p.rotate_zyz(0.0, 0.1, a) is Err(_))
}

///|
test "tiny ZYZ bands round only after the last turn" {
  let u = 0x1.0p-1074
  let p = Spectrum::new(1, [1.4e308, 0.0, 0.0, u]).unwrap()
  // cos(0.88)^2 and sin(0.88)cos(0.88) are both strictly below 1/2.
  let q = p.rotate_zyz(0.0, 0.88, 0.88).unwrap()
  assert_eq(q.values(), [1.4e308, u, 0.0, 0.0])
}
