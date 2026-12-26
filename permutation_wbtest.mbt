///|
test "DH1 quarter Y permutation must preserve an exact degree-four nodal meridian" {
  let grid = DriscollHealyGrid::new(7).unwrap()
  let p = grid.direction(100).unwrap() // ring 6, longitude 4
  let q = p.rotate_zyz(0.0, @math.PI / 2.0, 0.0).unwrap()
  let direct = grid.direction(131).unwrap() // ring 8, longitude 3
  let (x, y, z) = p.cartesian()
  assert_eq((z, y, -x), direct.cartesian())
  assert_eq(q.cartesian(), direct.cartesian())
  assert_eq(q.distance(direct), 0.0)
  assert_eq(q.theta(), direct.theta())
  assert_eq(q.phi(), direct.phi())
  assert_eq(real_harmonic(4, 4, direct).unwrap(), 0.0)
  let f = Spectrum::zeros(4)
    .unwrap()
    .with_coefficient(4, 4, 0x1.0p60)
    .unwrap()
    .with_coefficient(0, 0, (4.0 * @math.PI).sqrt())
    .unwrap()
  let expected = f.evaluate(direct).unwrap()
  let actual = f.evaluate(q).unwrap()
  assert_true((expected - 1.0).abs() < 1.0e-14)
  assert_eq(actual, expected)
  assert_eq(real_harmonic(4, 4, q).unwrap(), 0.0)
}

///|
test "signed Y quarter turns transfer DH rings through both Z shifts" {
  let q = @math.PI / 2.0
  // Include a non-binary ring spacing. After the inner Z turn x is zero.
  for m in [4, 6] {
    let grid = DriscollHealyGrid::new(2 * m - 1).unwrap()
    let n = 4 * m
    for k in 0..<(2 * m) {
      let p = grid.direction(2 * k * n).unwrap()
      for sy in [-1, 1] {
        for sb in [-1, 1] {
          let a = q
          let b = sb.to_double() * q
          let g = sy.to_double() * q
          let r = p.rotate_zyz(a, b, g).unwrap()
          let j = if sb > 0 { sy * k } else { n / 2 - sy * k }
          let direct = grid.direction(n * (n / 2) + (n + m + j) % n).unwrap()
          assert_true(r.distance(direct) < 2.0e-15)
          assert_true(r.grid_count > 0)
          assert_eq(r.grid_index * n, direct.grid_index * r.grid_count)
          let order = if k % 2 == 0 { -m } else { m }
          assert_eq(real_harmonic(m, order, r).unwrap(), 0.0)
        }
      }
    }
  }
}

///|
test "equatorial GL longitudes survive a quarter turn and its inverse" {
  let grid = SphereGrid::oversampled(4, 5, 15).unwrap()
  for j in [3, 6, 9, 12] {
    let p = grid.direction(30 + j).unwrap()
    for b in [-@math.PI / 2.0, @math.PI / 2.0] {
      let r = p
        .rotate_zyz(0.0, b, 0.0)
        .unwrap()
        .rotate_zyz(0.0, -b, 0.0)
        .unwrap()
      assert_true(r.distance(p) < 2.0e-15)
      assert_eq(real_harmonic(5, -5, r).unwrap(), 0.0)
    }
  }
}

///|
test "reflected and permuted binary colatitudes retain their exact phase" {
  let q = @math.PI / 2.0
  let t = 3.0 * @math.PI / 8.0
  let p = Direction::new(t, 0.0).unwrap()
  for b in [0.0, q, -q, @math.PI] {
    let r = p.rotate_zyz(q, b, 0.0).unwrap().rotate_zyz(0.0, q, 0.0).unwrap()
    let expected = Direction::new(q, t + b).unwrap()
    assert_true(r.distance(expected) < 2.0e-15)
    assert_eq(real_harmonic(4, 4, r).unwrap(), 0.0)
  }
}

///|
test "nearby directions and rotations are not rounded onto a nodal meridian" {
  let q = @math.PI / 2.0
  let t = 3.0 * @math.PI / 8.0
  let p = Direction::new(t, q).unwrap()
  // Even an atan2 that rounds to t is not a certificate of a DH ring.
  let ordinary = Direction::from_cartesian(0.0, @math.sin(t), @math.cos(t)).unwrap()
  assert_eq(ordinary.rotate_zyz(0.0, q, 0.0).unwrap().grid_count, 0)
  for d in [-0x1.0p-49, 0x1.0p-49] {
    let near = Direction::new(t + d, q).unwrap()
    let cart = Direction::from_cartesian(
      0.0,
      @math.sin(t + d),
      @math.cos(t + d),
    ).unwrap()
    for
      r in [
        near.rotate_zyz(0.0, q, 0.0).unwrap(),
        cart.rotate_zyz(0.0, q, 0.0).unwrap(),
        p.rotate_zyz(d, q, 0.0).unwrap(),
      ] {
      assert_eq(r.grid_count, 0)
      assert_true(real_harmonic(4, 4, r).unwrap() * d > 0.0)
    }
    for
      r in [
        p.rotate_zyz(0.0, q + d, 0.0).unwrap(),
        p.rotate_zyz(0.0, q, d).unwrap(),
        Direction::new(t, q + d).unwrap().rotate_zyz(0.0, q, 0.0).unwrap(),
      ] {
      let (_, _, z) = r.cartesian()
      assert_true(z != 0.0)
    }
  }
}

///|
test "signed permutations restore off-equator meridians when their plane returns" {
  let grid = SphereGrid::oversampled(4, 5, 15).unwrap()
  let q = @math.PI / 2.0
  for j in [3, 6, 9, 12] {
    let p = grid.direction(15 + j).unwrap()
    // T(x,y,z)=(-y,z,-x). T^2 Ry(pi) T is exactly Rz(pi).
    let r = p
      .rotate_zyz(q, q, 0.0)
      .unwrap()
      .rotate_zyz(0.0, @math.PI, 0.0)
      .unwrap()
      .rotate_zyz(q, q, 0.0)
      .unwrap()
      .rotate_zyz(q, q, 0.0)
      .unwrap()
    let expected = p.rotate_zyz(@math.PI, 0.0, 0.0).unwrap()
    assert_true(r.distance(expected) < 2.0e-15)
    assert_eq(real_harmonic(5, -5, r).unwrap(), 0.0)
    for a in [0.0, q, @math.PI, -q] {
      for b in [q, -q] {
        for g in [0.0, q, @math.PI, -q] {
          let r = p.rotate_zyz(a, b, g).unwrap()
          let back = r.rotate_zyz(-g, -b, -a).unwrap()
          assert_true(back.distance(p) < 2.0e-15)
          assert_true(back.grid_count > 0)
          assert_eq(back.grid_index * 15, j * back.grid_count)
          assert_eq(real_harmonic(5, -5, back).unwrap(), 0.0)
        }
      }
    }
  }
}

///|
test "odd DH rings transfer the full 1/256 turn resolution at order 64" {
  let grid = DriscollHealyGrid::new(63).unwrap()
  for ring in [1, 31, 65, 127] {
    let p = grid.direction(128 * ring + 32).unwrap()
    let r = p.rotate_zyz(0.0, @math.PI / 2.0, 0.0).unwrap()
    assert_eq(real_harmonic(64, 64, r).unwrap(), 0.0)
    let shifted = r.rotate_zyz(@math.PI / 128.0, 0.0, 0.0).unwrap()
    assert_eq(real_harmonic(64, -64, shifted).unwrap(), 0.0)
  }
}
