///|
test "quadrature preserves a small center between opposite endpoint samples" {
  let q = gauss_legendre(3).unwrap()
  for a in [1.0e20, 1.0e300] {
    close(q.integrate([a, 1.0, -a]).unwrap(), 8.0 / 9.0, 1.0e-14)
  }
}

///|
test "quadrature rounds a constant once after weighting the whole interval" {
  let u = 0x1.0p-1074
  for n in [8, 17, 128, 256] {
    let q = gauss_legendre(n).unwrap()
    for c in [u, -u, 3.0 * u] {
      assert_eq(q.integrate(Array::make(n, c)).unwrap() / u, 2.0 * (c / u))
    }
  }
}

///|
test "DH equator and tensor grid meridians agree with the dipole zeros" {
  let gl = SphereGrid::oversampled(1, 3, 4).unwrap()
  let dh = DriscollHealyGrid::new(1).unwrap()
  let dc = (4.0 * @math.PI).sqrt()
  let x = Spectrum::new(1, [dc, 0.0, 0.0, 1.0e20]).unwrap()
  let z = Spectrum::new(1, [dc, 0.0, 1.0e20, 0.0]).unwrap()
  close(z.synthesize_dh(dh).unwrap()[8], 1.0, 1.0e-14)
  close(x.synthesize_dh(dh).unwrap()[9], 1.0, 1.0e-14)
  close(x.synthesize(gl).unwrap()[5], 1.0, 1.0e-14)
  close(x.synthesize(gl).unwrap()[7], 1.0, 1.0e-14)
}

///|
test "samples on a nodal meridian cannot excite the orthogonal Fourier mode" {
  let dh = DriscollHealyGrid::new(1).unwrap()
  let v = Array::make(dh.size(), 0.0)
  v[9] = 1.0e20
  let f = dh.analyze(v).unwrap()
  assert_eq(f.values()[2], 0.0)
  assert_eq(f.values()[3], 0.0)
  let g = SphereGrid::oversampled(2, 3, 8).unwrap()
  let w = Array::make(g.size(), 0.0)
  w[9] = 1.0e20
  assert_eq(g.analyze(w).unwrap().coefficient(2, 2).unwrap(), 0.0)
}

///|
test "quarter and half turns do not leak strong modes into orthogonal components" {
  let s = Spectrum::new(1, [0.0, 1.0, 2.0, 1.0e20]).unwrap()
  let quarter = @math.PI / 2.0
  assert_eq(s.rotate_z(quarter).unwrap().values()[3], -1.0)
  assert_eq(s.rotate_y(quarter).unwrap().values()[3], -2.0)
  assert_eq(s.rotate_y(-@math.PI).unwrap().values(), [0.0, 1.0, -2.0, -1.0e20])
  let d = Direction::new(0.0, 0.0).unwrap()
  assert_eq(
    d.rotate_zyz(quarter, quarter, 0.0).unwrap().cartesian(),
    (0.0, 1.0, 0.0),
  )
  let near = quarter + 0x1.0p-52
  assert_true(s.rotate_z(near).unwrap().values()[3].abs() > 1000.0)
}

///|
test "point and tensor synthesis round a sum of tiny modes only once" {
  let u = 0x1.0p-1074
  let s = Spectrum::new(1, [u, -u, u, -u]).unwrap()
  let d = Direction::from_cartesian(1.0, 1.0, 1.0).unwrap()
  // Four terms u/sqrt(4*pi) yield 1.128... units, not zero.
  assert_eq(s.evaluate(d).unwrap() / u, 1.0)
  let g = SphereGrid::oversampled(1, 3, 4).unwrap()
  let h = DriscollHealyGrid::new(1).unwrap()
  assert_eq(s.synthesize(g).unwrap()[4] / u, 1.0)
  assert_eq(s.synthesize_dh(h).unwrap()[8] / u, 1.0)
}

///|
test "subnormal gradient contributions survive the tangent projection" {
  let u = 0x1.0p-1074
  let a = Array::make(9, 0.0)
  a[index_of(1, 1)] = u
  a[index_of(2, 1)] = 2.0 * u
  let s = Spectrum::new(2, a).unwrap()
  let (x, _, _) = s
    .gradient(Direction::new(0.0, 0.0).unwrap())
    .unwrap()
    .components()
  // -(sqrt(3/4pi) + 2*sqrt(15/4pi)) = -2.6737... in units of u.
  assert_eq(x / u, -3.0)
  a[index_of(1, 1)] = 0.0
  a[index_of(1, 0)] = -u
  let t = Spectrum::new(2, a).unwrap()
  let (_, _, z) = t
    .gradient(Direction::new(@math.PI / 2.0, 0.0).unwrap())
    .unwrap()
    .components()
  assert_eq(z / u, -3.0)
}

///|
test "grid direction and higher order rotations preserve exact parity zeros" {
  let g = SphereGrid::oversampled(4, 5, 16).unwrap()
  let v = Array::make(25, 0.0)
  v[index_of(4, 4)] = 1.0e20
  let s = Spectrum::new(4, v).unwrap()
  assert_eq(s.evaluate(g.direction(33).unwrap()).unwrap(), 0.0)
  for angle in [@math.PI / 2.0, -@math.PI / 2.0, 1.5 * @math.PI] {
    let r = s.rotate_y(angle).unwrap()
    assert_eq(r.coefficient(4, 1).unwrap(), 0.0)
    assert_eq(r.coefficient(4, 3).unwrap(), 0.0)
    assert_eq(s.rotate_z(angle).unwrap().values(), v)
  }
}

///|
test "exact binary fractions of a turn respect mode order without snapping neighbors" {
  for m in [2, 4, 8, 16, 32, 64] {
    let s = Spectrum::zeros(m).unwrap().with_coefficient(m, m, 1.0e20).unwrap()
    let phi = @math.PI / (2 * m).to_double()
    let d = Direction::new(@math.PI / 2.0, phi).unwrap()
    assert_eq(s.evaluate(d).unwrap(), 0.0)
    assert_eq(s.rotate_z(-phi).unwrap().coefficient(m, m).unwrap(), 0.0)
    let near = phi + 0x1.0p-52 / m.to_double()
    assert_true(
      s.rotate_z(near).unwrap().coefficient(m, m).unwrap().abs() > 1000.0,
    )
    assert_true(
      s.evaluate(Direction::new(@math.PI / 2.0, near).unwrap()).unwrap().abs() >
      1000.0,
    )
  }
}

///|
test "a huge vanishing mode or cancelling pair must not erase a tiny signal" {
  let u = 0x1.0p-1074
  let s = Spectrum::new(1, [4.0 * u, 0.0, 1.0e308, 0.0]).unwrap()
  let eq = Direction::new(@math.PI / 2.0, 0.0).unwrap()
  assert_eq(s.evaluate(eq).unwrap() / u, 1.0)
  let dh = DriscollHealyGrid::new(1).unwrap()
  assert_eq(s.synthesize_dh(dh).unwrap()[8] / u, 1.0)
  let q = gauss_legendre(3).unwrap()
  assert_eq(q.integrate([1.0e308, u, -1.0e308]).unwrap() / u, 1.0)
  let grid = SphereGrid::oversampled(0, 3, 1).unwrap()
  let samples = [1.0e307, u, -1.0e307]
  assert_eq(grid.integrate(samples).unwrap() / u, 6.0)
  assert_eq(grid.analyze(samples).unwrap().values()[0] / u, 2.0)
  let t = Spectrum::new(1, [0.0, 4.0 * u, 0.0, 1.0e308]).unwrap()
  let (_, gy, _) = t
    .gradient(Direction::new(0.0, 0.0).unwrap())
    .unwrap()
    .components()
  assert_eq(gy / u, -2.0)
}

///|
test "inner products scale each magnitude before pointwise multiplication" {
  let u = 0x1.0p-1074
  let g = SphereGrid::oversampled(0, 3, 1).unwrap()
  for x in [1.0, 1.0e154, 1.0e308] {
    let a = [x, u, -x]
    let b = [x, 0.5, x]
    // 2*pi*(8/9)*(u/2) rounds to 3u, independently of the odd part.
    assert_eq(g.inner_product(a, b).unwrap() / u, 3.0)
    assert_eq(g.inner_product(b, a).unwrap() / u, 3.0)
    assert_eq(
      g.inner_product([x, 1.0, -x], b).unwrap(),
      g.weight(1).unwrap() / 2.0,
    )
  }
  let sparse = SphereGrid::oversampled(0, 1, 64).unwrap()
  let v = Array::make(64, 0.0)
  v[0] = 1.0e308
  close(
    sparse.inner_product(v, Array::make(64, 4.0)).unwrap() / v[0],
    @math.PI / 4.0,
    1.0e-15,
  )
  assert_true(
    rejected(g.inner_product([1.0e308, 0.0, 0.0], [1.0e308, 0.0, 0.0])),
  )
}

///|
test "kernel projection preserves cancellation, exponent range and callback order" {
  let mut calls = 0
  let k = ZonalKernel::project(0, 3, fn(x) {
    calls += 1
    if x == 0.0 {
      1.0
    } else if x < 0.0 {
      1.0e308
    } else {
      -1.0e308
    }
  }).unwrap()
  assert_eq(calls, 3)
  close(k.gains()[0], 16.0 * @math.PI / 9.0, 1.0e-14)
  let u = 0x1.0p-1074
  let c = ZonalKernel::project(4, 128, fn(_) { u }).unwrap().gains()
  assert_eq(c[0] / u, 13.0)
  assert_eq(c[1], 0.0)
  assert_eq(c[4], 0.0)
  let mixed = ZonalKernel::project(0, 3, fn(x) {
    if x == 0.0 {
      u
    } else {
      1.0e308 * x
    }
  }).unwrap()
  assert_eq(mixed.gains()[0] / u, 6.0)
  assert_true(rejected(ZonalKernel::project(0, 3, fn(_) { 1.0e308 })))
}

///|
test "Poisson divides by the exact integer eigenvalue at subnormal ties" {
  let u = 0x1.0p-1074
  for l in 1..<65 {
    let lambda = (l * (l + 1)).to_double()
    let v = Spectrum::zeros(l)
      .unwrap()
      .with_coefficient(l, 0, 1.5 * lambda * u)
      .unwrap()
    assert_eq(v.poisson(0.0).unwrap().coefficient(l, 0).unwrap() / u, -2.0)
  }
}

///|
test "screened solve avoids a rounded intermediate before final division" {
  let u = 0x1.0p-1074
  let s = Spectrum::new(1, [u, 4.0 * u, 1.0e308, -4.0 * u]).unwrap()
  let v = s.screened_poisson(3.0).unwrap().values()
  assert_eq(v[0], u)
  assert_eq(v[1] / u, 1.0)
  assert_eq(v[3] / u, -1.0)
  assert_eq(s.screened_poisson(1.0e308).unwrap().values()[2], 0.5)
}

///|
test "fit retains the tiny group mean between opposite huge observations" {
  let u = 0x1.0p-1074
  for l in [0, 1, 2] {
    let g = SphereGrid::new(l).unwrap()
    let ds = Array::makei(g.size() * 4, fn(i) { g.direction(i / 4).unwrap() })
    for a in [1.0e150, 1.0e308] {
      for sign in [-1.0, 1.0] {
        let ys = Array::makei(ds.length(), fn(i) {
          match i % 4 {
            0 => a
            1 => sign * u
            2 => -a
            _ => 1.0e308
          }
        })
        let ws = Array::makei(ds.length(), fn(i) {
          if i % 4 == 3 {
            0.0
          } else {
            1.0
          }
        })
        let f = fit_weighted(l, ds, ys, ws).unwrap()
        // Each group has mean +/- u/3. Round only after multiplying by sqrt(4*pi).
        assert_eq(f.spectrum().values()[0] / u, sign)
        close(f.weighted_rms() / a, (2.0 / 3.0).sqrt(), 1.0e-14)
      }
    }
  }
}
