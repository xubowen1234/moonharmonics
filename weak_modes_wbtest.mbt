///|
/// Highest-order real harmonic evaluated on a meridian. Compute the
/// normalization by ratios, independently of the rotation generator.
fn sectoral_factor(l : Int32, beta : Double) -> Double {
  let mut v = 2.0.sqrt()
  for i = 1; i <= l; i = i + 1 {
    v *= (1.0 - 0.5 / i.to_double()).sqrt() * @math.sin(beta)
  }
  v
}

///|
test "a single small Y step carries a sectoral mode all the way to the pole" {
  let north = Direction::new(0.0, 0.0).unwrap()
  for l in [18, 19, 20, 24, 32, 64] {
    for b in [0.48 / (l + 1).to_double(), -1.75 / (l + 1).to_double()] {
      let a = if l == 19 { 1.0e33 } else { 1.0 }
      let f = Spectrum::zeros(l).unwrap().with_coefficient(l, l, a).unwrap()
      let expected = a *
        sectoral_factor(l, b) *
        ((2 * l + 1).to_double() / (4.0 * @math.PI)).sqrt()
      let actual = f.rotate_y(b).unwrap().evaluate(north).unwrap()
      close(actual / expected, 1.0, 1.0e-12)
      if l == 19 && b > 0.0 {
        close(actual, 149.3686616042211, 1.0e-10)
      }
    }
  }
}

///|
test "Y rotation resolves far orders in both cosine and sine subspaces" {
  for l in [19, 24, 64] {
    let b = -0.44 / (l + 1).to_double()
    let input = Spectrum::zeros(l)
      .unwrap()
      .with_coefficient(l, 0, 1.0)
      .unwrap()
      .with_coefficient(l, -l, 1.0)
      .unwrap()
    let out = input.rotate_y(b).unwrap()
    close(out.coefficient(l, l).unwrap() / sectoral_factor(l, -b), 1.0, 1.0e-12)
    let sine = sectoral_factor(l, b) /
      @math.sin(b) *
      (2.0 * l.to_double() / (l + 1).to_double()).sqrt()
    close(out.coefficient(l, -1).unwrap() / sine, 1.0, 1.0e-12)
  }
}

///|
test "Y rotation keeps a finite quadratic term even when the angle squared underflows" {
  let s = Spectrum::zeros(2).unwrap().with_coefficient(2, 0, 1.0e300).unwrap()
  let y = s.rotate_y(1.0e-170).unwrap().coefficient(2, 2).unwrap()
  close(y / (0.5 * 3.0.sqrt() * 1.0e-40), 1.0, 1.0e-13)
}

///|
test "dipole evaluation encoding and projection keep tiny signed Cartesian components" {
  for u in [0x1.0p-1074, -0x1.0p-1074, 0x1.0p-1050] {
    for m in [-1, 0, 1] {
      let d = if m == -1 {
        Direction::from_cartesian(1.0, u, 0.0).unwrap()
      } else if m == 1 {
        Direction::from_cartesian(u, 1.0, 0.0).unwrap()
      } else {
        Direction::from_cartesian(1.0, 0.0, u).unwrap()
      }
      let a = if m == 0 { 1.0e308 } else { -1.0e308 }
      let expected = 1.0e308 * u * (3.0 / (4.0 * @math.PI)).sqrt()
      let f = Spectrum::zeros(1).unwrap().with_coefficient(1, m, a).unwrap()
      close(f.evaluate(d).unwrap() / expected, 1.0, 1.0e-13)
      let enc = encode_direction(1, d, a).unwrap()
      close(enc.coefficient(1, m).unwrap() / expected, 1.0, 1.0e-13)
      let p = ProjectionAccumulator::new(1).unwrap()
      p.push(d, a, 1.0).unwrap()
      close(
        p.spectrum().unwrap().coefficient(1, m).unwrap() / expected,
        1.0,
        1.0e-13,
      )
    }
  }
}

///|
test "tiny equatorial and meridian offsets survive a mixed quadrupole and its gradient" {
  let u = 0x1.0p-1074
  let a = 1.0e306
  let expected = -(u * a) * (15.0 / (4.0 * @math.PI)).sqrt()
  // Y(2,-1) = -sqrt(15/(4 pi)) y*z; check the z and y derivatives separately.
  let f = Spectrum::zeros(2).unwrap().with_coefficient(2, -1, a).unwrap()
  let d = Direction::from_cartesian(1.0, u, 0.0).unwrap()
  let (_, _, z) = f.gradient(d).unwrap().components()
  close(z / expected, 1.0, 1.0e-13)
  let e = Direction::from_cartesian(1.0, 0.0, u).unwrap()
  let (_, y, _) = f.gradient(e).unwrap().components()
  close(y / expected, 1.0, 1.0e-13)
}

///|
test "a nearly half turn preserves the small offset on both sides of pi" {
  let f = Spectrum::zeros(19).unwrap().with_coefficient(19, 19, 1.0e40).unwrap()
  for b in [@math.PI - 0.013, -@math.PI + 0.013, @math.PI + 0.013] {
    let result = f.rotate_y(b).unwrap().coefficient(19, 0).unwrap()
    close(result / (1.0e40 * sectoral_factor(19, b)), 1.0, 1.0e-12)
  }
}

///|
test "Y rotation does not erase an isolated subnormal in a large real band" {
  let u = 0x1.0p-1074
  let f = Spectrum::zeros(6)
    .unwrap()
    .with_coefficient(6, 0, 1.0e308)
    .unwrap()
    .with_coefficient(6, 6, u)
    .unwrap()
  let result = f.rotate_y(1.0e-170).unwrap()
  assert_eq(result.coefficient(6, 6).unwrap(), u)
}

///|
test "a near-equator zonal derivative retains the term linear in z" {
  let u = -0x1.0p-1074
  let d = Direction::from_cartesian(1.0, 0.0, u).unwrap()
  let f = Spectrum::zeros(2).unwrap().with_coefficient(2, 0, 1.0e308).unwrap()
  let (_, _, z) = f.gradient(d).unwrap().components()
  close(z / (u * 1.0e308 * 3.0 * (5.0 / (4.0 * @math.PI)).sqrt()), 1.0, 1.0e-13)
}
